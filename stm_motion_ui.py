"""Independent drift diagnosis and near-start conditioning panels.

Neither panel controls the instrument or changes the fitted calibration. A low
bias recipe is an experimental pre-motion, not a verified no-write operation.
"""
from __future__ import annotations

import json
from pathlib import Path
from tkinter import StringVar, Canvas, filedialog, messagebox, ttk

import numpy as np
from scipy import ndimage
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.widgets import RectangleSelector

from stm_image_io import read_stm_source


def _number(text, label):
    try:
        value = float(text)
    except (TypeError, ValueError):
        raise ValueError(f"请填写{label}") from None
    if not np.isfinite(value):
        raise ValueError(f"{label}必须是有限数值")
    return value


def _display(source):
    """Normalize only for display; invalid pixels never become observations."""
    data = np.asarray(source["data"], dtype=float)
    valid = source["valid_mask"] & np.isfinite(data)
    if not valid.any():
        raise ValueError("图像没有有效数据")
    low, high = np.percentile(data[valid], [1, 99])
    out = np.zeros(data.shape)
    out[valid] = np.clip((data[valid] - low) / max(high - low, np.finfo(float).eps), 0, 1)
    return out


class MotionTools:
    def __init__(self, app, file_types):
        self.app = app
        self.file_types = file_types
        self.frames = []
        self.drift_result = None
        self.pre_plan = None
        self.marker_frame = None
        self.selector = None
        self.channel_keys = {"自动选择（请核对）": "auto"}
        self.vars = {key: StringVar(value=value) for key, value in {
            "channel": "自动选择（请核对）", "time": "", "max_shift": "20", "roi": "",
            "formal_path": "", "pre_bias": "", "formal_bias": "", "axis": "X",
            "distance": "10", "cycles": "5", "center": "",
        }.items()}
        self.drift_info = StringVar(value="导入同区域、同读取条件的至少两帧，填写相对采集时间（秒）。")
        self.pre_info = StringVar(value="选择正式写入 XML；校准导出后会自动填入刚导出的补偿文件。")
        self.drift_page, drift, self.drift_actions = self._page("漂移测量")
        self.pre_page, pre, self.pre_actions = self._page("起点预运动")
        self.drift_plot = self._plot("漂移测量", two_axes=True)
        self.pre_plot = self._plot("预运动轨迹")
        self._build_drift(drift)
        self._build_pre(pre)
        self.drift_plot[2].mpl_connect("button_press_event", self._marker_click)
        self.vars["channel"].trace_add("write", lambda *_args: self._channel_changed())
        for key in ("max_shift", "roi"):
            self.vars[key].trace_add("write", lambda *_args: self._clear_drift())
        for key in ("formal_path", "pre_bias", "formal_bias", "axis", "distance", "cycles", "center"):
            self.vars[key].trace_add("write", lambda *_args: self._clear_pre())

    def _page(self, title):
        page = ttk.Frame(self.app.input_tabs)
        self.app.input_tabs.add(page, text=title)
        toolbar = ttk.Frame(page, padding=5)
        toolbar.pack(side="bottom", fill="x")
        toolbar.columnconfigure(1, weight=1)
        area = Canvas(page, width=420, highlightthickness=0)
        scroll = ttk.Scrollbar(page, orient="vertical", command=area.yview)
        area.configure(yscrollcommand=scroll.set)
        scroll.pack(side="right", fill="y")
        area.pack(side="left", fill="both", expand=True)
        panel = ttk.Frame(area, padding=8)
        item = area.create_window((0, 0), window=panel, anchor="nw")
        panel.bind("<Configure>", lambda event: area.configure(scrollregion=area.bbox("all")))
        area.bind("<Configure>", lambda event: area.itemconfigure(item, width=event.width))
        # Only these two pages handle the wheel; plotting/calibration controls
        # keep their existing bindings. The scrollbar is also always available.
        def wheel(event):
            if str(event.widget).startswith(str(page)):
                area.yview_scroll(-int(event.delta / 120), "units")
                return "break"
        self.app.root.bind("<MouseWheel>", wheel, add="+")
        panel.columnconfigure(1, weight=1)
        return page, panel, toolbar

    def _plot(self, title, two_axes=False):
        panel = ttk.Frame(self.app.preview_tabs)
        self.app.preview_tabs.add(panel, text=title)
        fig = Figure(figsize=(7, 5), dpi=100)
        axes = fig.subplots(1, 2) if two_axes else [fig.add_subplot(111)]
        canvas = FigureCanvasTkAgg(fig, master=panel)
        canvas.get_tk_widget().pack(fill="both", expand=True)
        self.app.theme.register_figure(fig, canvas)
        return fig, axes, canvas, panel

    def _entry(self, panel, key, label, row):
        ttk.Label(panel, text=label).grid(row=row, column=0, sticky="w", padx=3, pady=5)
        ttk.Entry(panel, textvariable=self.vars[key], width=20).grid(row=row, column=1, sticky="we", pady=5)

    def _note(self, panel, text, row, variable=None):
        ttk.Label(panel, text=text, textvariable=variable, wraplength=385).grid(
            row=row, column=0, columnspan=2, sticky="w", pady=8)

    def _build_drift(self, panel):
        self._note(panel, "重复读取 → 配准 → 测量表观漂移（不改校准模型）", 0)
        buttons = ttk.Frame(panel)
        buttons.grid(row=1, column=0, columnspan=2, sticky="w")
        ttk.Button(buttons, text="添加图像…", command=self.add_frames).pack(side="left")
        ttk.Button(buttons, text="删除选中帧", command=self.remove_frame).pack(side="left", padx=5)
        self.frame_list = ttk.Treeview(panel, columns=("file", "time"), show="headings", height=5,
                                      selectmode="browse")
        self.frame_list.heading("file", text="文件（按采集顺序）")
        self.frame_list.heading("time", text="采集时间 / s")
        self.frame_list.column("file", width=255, stretch=True)
        self.frame_list.column("time", width=85, stretch=False)
        self.frame_list.grid(row=2, column=0, columnspan=2, sticky="we", pady=6)
        self.frame_list.bind("<<TreeviewSelect>>", self._select_frame)
        self._entry(panel, "time", "选中帧相对采集时间 (s)", 3)
        ttk.Button(panel, text="记录时间", command=self.set_time).grid(row=4, column=1, sticky="w")
        ttk.Label(panel, text="统一数据通道").grid(row=5, column=0, sticky="w")
        self.channel_box = ttk.Combobox(panel, textvariable=self.vars["channel"],
            values=list(self.channel_keys), state="readonly")
        self.channel_box.grid(row=5, column=1, sticky="we", pady=5)
        self._entry(panel, "max_shift", "最大搜索位移 (px)", 6)
        self._entry(panel, "roi", "参考区 x0,y0,x1,y1", 7)
        buttons = ttk.Frame(panel)
        buttons.grid(row=8, column=0, columnspan=2, sticky="w")
        ttk.Button(buttons, text="框选参考区", command=self.pick_roi).pack(side="left")
        ttk.Button(buttons, text="点选同一参考标记", command=self.pick_marker).pack(side="left", padx=5)
        ttk.Button(buttons, text="清除参考", command=self.clear_reference).pack(side="left")
        self._note(panel, "参考区可留空。周期点阵可能相差整数个周期；优先选非周期缺陷。也可逐帧点击同一个标记，提供粗位移先验（不是强制拟合）。", 9)
        self.measure_button = ttk.Button(self.drift_actions, text="测量漂移", command=self.measure)
        self.measure_button.grid(row=0, column=0, sticky="w", padx=3)
        self.drift_save = ttk.Button(self.drift_actions, text="保存漂移报告…", command=self.save_drift, state="disabled")
        self.drift_save.grid(row=0, column=1, sticky="w", padx=3)
        self._note(panel, "", 11, self.drift_info)
        self._note(panel, "首帧可记为 0；其余填写真实时间差。文件创建/修改时间不作为采集时间。两帧仅给平均速度，多帧用于检查趋势。\n结果包含读扫描的影响，不直接叠加到现有补偿；px/s 不是绝对 nm/s。", 12)

    def _build_pre(self, panel):
        self._note(panel, "在正式起点附近低偏压往复，最后返回正式首点", 0)
        self._note(panel, "正式写入 XML（建议选择刚导出的补偿文件）", 1)
        ttk.Entry(panel, textvariable=self.vars["formal_path"]).grid(row=2, column=0, columnspan=2, sticky="we")
        ttk.Button(panel, text="选择正式 XML…", command=self.pick_formal).grid(row=3, column=0, sticky="w")
        self._entry(panel, "pre_bias", "预运动 Bias (V，手动输入)", 4)
        self._entry(panel, "formal_bias", "正式起点 Bias (V，若未指定)", 5)
        ttk.Label(panel, text="往复方向").grid(row=6, column=0, sticky="w")
        ttk.Combobox(panel, textvariable=self.vars["axis"], values=["X", "Y", "XY"],
                     state="readonly").grid(row=6, column=1, sticky="we", pady=5)
        self._entry(panel, "distance", "峰峰距离（原 XML 单位）", 7)
        self._entry(panel, "cycles", "往复次数（正整数）", 8)
        self._entry(panel, "center", "附近中心 x,y（留空为首点）", 9)
        self._note(panel, "X / Y 表示沿对应轴往返；XY 表示分别沿两轴往返。距离是两端之间的总跨度。此页用于共享 0–511 画布的正式 XML，原 XML 单位不自动解释为 nm。越界会阻止导出。", 10)
        ttk.Button(self.pre_actions, text="生成 / 预览预运动", command=self.preview_pre).grid(row=0, column=0, sticky="w", padx=3)
        self.pre_save = ttk.Button(self.pre_actions, text="导出预运动 XML…", command=self.save_pre, state="disabled")
        self.pre_save.grid(row=0, column=1, sticky="w", padx=3)
        self.combined_save = ttk.Button(self.pre_actions, text="导出预运动 + 正式 XML…", command=lambda: self.save_pre(True), state="disabled")
        self.combined_save.grid(row=1, column=0, columnspan=2, sticky="w", padx=3, pady=4)
        self._note(panel, "", 13, self.pre_info)
        self._note(panel, "较低 Bias 不保证无写入。这是初始运动状态预处理，不是已标定的蠕变逆补偿。标定写入与正式写入应使用相同预运动设置；开启或更改后需复核旧标定。\n速度、停留和反馈参数沿用正式首点配方；实际频率及动作生效时机仍需核验。运行前在仪器侧确认低 Bias；独立运行后恢复正式 Bias。合并需颜色槽足够且正式首点明确恢复 Bias。", 14)

    def _clear_drift(self):
        self.drift_result = None
        self.drift_save.configure(state="disabled")
        self.drift_info.set("输入已改变，请重新测量漂移。")
        self.drift_plot[1][1].clear()
        self.drift_plot[1][1].set_title("尚未测量 / 输入已改变")
        self.drift_plot[2].draw_idle()

    def _clear_pre(self):
        self.pre_plan = None
        self.pre_save.configure(state="disabled")
        self.combined_save.configure(state="disabled")
        self.pre_info.set("参数已改变，请重新生成预运动。")
        self.pre_plot[1][0].clear()
        self.pre_plot[1][0].set_title("请生成 / 预览预运动")
        self.pre_plot[2].draw_idle()

    def _channel_changed(self):
        for frame in self.frames:
            frame["marker"] = None
        self.marker_frame = None
        self._clear_drift()
        self._select_frame()

    def _error(self, title, error):
        self.app.ui.messagebox.showerror(title, str(error), parent=self.app.root)

    def _selected(self):
        selection = self.frame_list.selection()
        if not selection:
            raise ValueError("请先选择一帧图像")
        return self.frames[int(selection[0])]

    def _source(self, frame):
        return read_stm_source(frame["path"], self.channel_keys[self.vars["channel"].get()])

    def add_frames(self):
        paths = self.app.ui.filedialog.askopenfilenames(parent=self.app.root, title="选择连续读取的同区域图像", filetypes=self.file_types)
        if not paths:
            return
        try:
            was_empty = not self.frames
            for path in paths:
                if any(Path(frame["path"]).resolve() == Path(path).resolve() for frame in self.frames):
                    continue
                self.frames.append({"path": str(path), "time": "0" if not self.frames else "", "marker": None})
            if was_empty and self.frames:
                source = read_stm_source(self.frames[0]["path"])
                self.channel_keys = {"自动选择（请核对）": "auto"}
                preferred = None
                for channel in source["channels"]:
                    label = f"ID {channel['channel_id']} · {channel['title']}"
                    self.channel_keys[label] = channel["channel_id"]
                    name = channel["title"].lower()
                    if "current" in name and "retrace" not in name:
                        preferred = label
                self.channel_box.configure(values=list(self.channel_keys))
                self.vars["channel"].set(preferred or "自动选择（请核对）")
            self._refresh_frames()
        except Exception as error:
            self._error("无法读取连续图像", error)

    def _refresh_frames(self):
        self._clear_drift()
        for item in self.frame_list.get_children():
            self.frame_list.delete(item)
        for index, frame in enumerate(self.frames):
            self.frame_list.insert("", "end", iid=str(index), values=(Path(frame["path"]).name, frame["time"]))
        if self.frames:
            self.frame_list.selection_set("0")

    def remove_frame(self):
        try:
            selection = self.frame_list.selection()
            if selection:
                self.frames.pop(int(selection[0]))
                self.marker_frame = None
                self._refresh_frames()
        except Exception as error:
            self._error("无法删除图像", error)

    def _select_frame(self, event=None):
        self.marker_frame = None
        if self.selector is not None:
            self.selector.set_active(False)
        if not self.frame_list.selection():
            return
        try:
            frame = self._selected()
            self.vars["time"].set(frame["time"])
            self._draw_frame(frame)
        except Exception as error:
            self.drift_info.set(str(error))

    def set_time(self):
        try:
            frame = self._selected()
            frame["time"] = str(_number(self.vars["time"].get(), "采集时间 (s)"))
            self.frame_list.set(self.frame_list.selection()[0], "time", frame["time"])
            self._clear_drift()
        except Exception as error:
            self._error("无法记录时间", error)

    def _draw_frame(self, frame):
        fig, axes, canvas, panel = self.drift_plot
        ax = axes[0]
        ax.clear()
        ax.imshow(_display(self._source(frame)), cmap="gray", origin="upper")
        ax.set_title(Path(frame["path"]).name)
        if frame["marker"] is not None:
            ax.plot(*frame["marker"], "y+", markersize=12)
        canvas.draw_idle()
        self.app.preview_tabs.select(panel)

    def pick_roi(self):
        try:
            if self.selector is not None:
                self.selector.set_active(False)
                self.selector.disconnect_events()
            self._draw_frame(self.frames[0])
            def chosen(start, end):
                if None in (start.xdata, start.ydata, end.xdata, end.ydata):
                    return
                x0, x1 = sorted((round(start.xdata), round(end.xdata)))
                y0, y1 = sorted((round(start.ydata), round(end.ydata)))
                self.vars["roi"].set(f"{x0},{y0},{x1},{y1}")
                self.selector.set_active(False)
            self.marker_frame = None
            self.selector = RectangleSelector(self.drift_plot[1][0], chosen, useblit=False, button=[1],
                                               minspanx=4, minspany=4, spancoords="data")
            self.drift_info.set("在首帧上框选非周期稳定参考区。")
        except Exception as error:
            self._error("无法框选参考区", error)

    def pick_marker(self):
        try:
            frame = self._selected()
            if self.selector is not None:
                self.selector.set_active(False)
            self.marker_frame = frame
            self._draw_frame(frame)
            self.drift_info.set("点击同一非周期标记；每帧都可点击，位移先验只用于排除整周期歧义。")
        except Exception as error:
            self._error("无法选择参考标记", error)

    def _marker_click(self, event):
        if self.marker_frame is None or event.inaxes != self.drift_plot[1][0] or event.button != 1:
            return
        if event.xdata is None or event.ydata is None:
            return
        frame = self.marker_frame
        source = self._source(frame)
        x, y = float(event.xdata), float(event.ydata)
        h, w = source["data"].shape
        if not (0 <= x <= w - 1 and 0 <= y <= h - 1):
            return
        frame["marker"] = [x, y]
        self.marker_frame = None
        self._clear_drift()
        self._draw_frame(frame)
        self.drift_info.set(f"标记记录在 ({x:.2f}, {y:.2f}) px；继续选择其他帧的同一标记或测量。")

    def clear_reference(self):
        self.vars["roi"].set("")
        for frame in self.frames:
            frame["marker"] = None
        self.marker_frame = None
        if self.selector is not None:
            self.selector.set_active(False)
        self._clear_drift()

    def measure(self):
        if self.app.busy:
            return
        from stm_drift import estimate_drift
        try:
            if len(self.frames) < 2:
                raise ValueError("至少需要两帧图像")
            # Times are explicit acquisition data, never derived from stat().
            times = [_number(frame["time"], "每帧真实相对采集时间") for frame in self.frames]
            sources = [self._source(frame) for frame in self.frames]
            roi = None
            if self.vars["roi"].get().strip():
                parts = self.vars["roi"].get().split(",")
                if len(parts) != 4:
                    raise ValueError("参考区格式为 x0,y0,x1,y1")
                numbers = [_number(part, "参考区坐标") for part in parts]
                if any(not value.is_integer() for value in numbers):
                    raise ValueError("参考区坐标必须为整数像素")
                roi = tuple(int(value) for value in numbers)
            protocols = []
            for source in sources:
                fields = source["metadata"].get("source_channel_fields", {})
                scan_fields = source["metadata"].get("source_fields", {})
                # Raster filenames are not protocol labels. Native channel
                # labels/direction/physical sampling must agree before fitting.
                label = source["title"] if source["source_format"] in {"MI", "GWY", "GSF"} else "raster"
                protocols.append((label, fields.get("direction"), fields.get("trace"),
                                  source.get("dx_nm"), source.get("dy_nm"),
                                  tuple(scan_fields.get(key) for key in (
                                      "scanUp", "scanAngle", "scanSpeed", "xOffset", "yOffset", "xLength", "yLength"))))
            reference_marker = self.frames[0]["marker"]
            priors = [None if reference_marker is None or frame["marker"] is None
                      else (np.array(frame["marker"]) - reference_marker).tolist() for frame in self.frames[1:]]
            result = estimate_drift([source["data"] for source in sources], times,
                valid_masks=[source["valid_mask"] for source in sources], roi_px=roi,
                max_shift_px=_number(self.vars["max_shift"].get(), "最大搜索位移"),
                protocol_ids=protocols, shift_priors_xy=priors)
            result["sources"] = [{"path": source["source_path"], "channel_id": source["channel_id"],
                "title": source["title"], "acquisition_time_s": value,
                "marker_px": frame["marker"]} for source, value, frame in zip(sources, times, self.frames)]
            result["physical_write_read_validated"] = False
            result["acquisition_protocol_verified"] = False
            result["protocol_checked_fields"] = ["channel label/direction", "nominal pixel scale",
                "available scanUp/scanAngle/scanSpeed/offset/extent metadata"]
            self.drift_result = result
            self.drift_save.configure(state="normal")
            accepted = result.get("accepted", False)
            velocity = result.get("velocity_px_s")
            text = f"{len(sources)} 帧；" + (f"平均/拟合速度 X={velocity[0]:.4g}, Y={velocity[1]:.4g} px/s" if velocity is not None else "未得到可信速度")
            if not accepted:
                blockers = result.get("blockers") or [reason for pair in result["pairs"] for reason in pair.get("blockers", [])]
                text += "\n配准未通过：" + "；".join(blockers)
            trend = result.get("trend", {})
            if trend.get("constant_velocity_supported") is False:
                text += f"\n恒速预测未通过（留帧 RMSE={trend['heldout_rmse_px']:.3g} px），不能据此外推。"
            elif trend.get("constant_velocity_supported") is True:
                text += f"\n恒速软件检查通过（留帧 RMSE={trend['heldout_rmse_px']:.3g} px）；尚非写入补偿验证。"
            else:
                text += "\n两帧/未通过配准时不能检验恒速预测。"
            text += "\n图像综合相对运动；静态补偿与手选中心未改变。"
            self.drift_info.set(text)
            self._draw_drift(sources, result, times)
            self.app.append_log(text)
        except Exception as error:
            self._clear_drift()
            self._error("无法测量漂移", error)

    def _draw_drift(self, sources, result, times):
        fig, axes, canvas, panel = self.drift_plot
        for ax in axes:
            ax.clear()
        reference = _display(sources[0])
        moving = _display(sources[1])
        shift = result["pairs"][0].get("move_image_to_reference_shift_yx")
        if shift is not None:
            moving = ndimage.shift(moving, shift, order=1, mode="constant", cval=0, prefilter=False)
        axes[0].imshow(np.stack((reference, moving, moving), axis=-1), origin="upper")
        axes[0].set_title("首帧红 / 次帧青 · 配准预览")
        shifts = np.asarray(result.get("observed_shifts_xy", []), dtype=float)
        if shifts.shape == (len(times), 2):
            axes[1].plot(times, shifts[:, 0], "o-", label="X")
            axes[1].plot(times, shifts[:, 1], "s-", label="Y")
            axes[1].legend()
        axes[1].set_xlabel("相对采集时间 (s)")
        axes[1].set_ylabel("观测位移 (px)")
        axes[1].set_title("不用于证明物理写入精度")
        fig.tight_layout()
        canvas.draw_idle()
        self.app.preview_tabs.select(panel)

    def _output_path(self, path):
        self.app.check_output_path(path)
        target = Path(path).resolve()
        sources = [Path(frame["path"]).resolve() for frame in self.frames]
        if self.vars["formal_path"].get().strip():
            sources.append(Path(self.vars["formal_path"].get()).resolve())
        if target in sources or any(target.exists() and source.exists() and target.samefile(source) for source in sources):
            raise ValueError("不能覆盖输入图像或正式 XML，请另存新文件")

    def save_drift(self):
        if self.drift_result is None:
            return
        try:
            path = self.app.ui.filedialog.asksaveasfilename(parent=self.app.root, title="保存漂移测量报告",
                defaultextension=".json", initialfile="drift_measurement.json", filetypes=[("JSON", "*.json")])
            if path:
                self._output_path(path)
                Path(path).write_text(json.dumps(self.drift_result, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
                self.app.append_log(f"漂移测量报告：{path}")
        except Exception as error:
            self._error("无法保存漂移报告", error)

    def use_formal_path(self, path):
        # This first release deliberately uses the user's shared native canvas.
        # Advanced nm mappings need their own reachable-domain conversion.
        data = self.app.result
        if data is not None and not data.get("shared_canvas", True):
            self.vars["formal_path"].set("")
            self.pre_info.set("正式文件已导出；起点预运动目前仅支持共享 0–511 画布，不自动套用自定义 nm 映射。")
            return
        self.vars["formal_path"].set(str(path))
        self.pre_info.set("已填入刚导出的补偿 XML；设置往复距离、次数及低 Bias 后预览。")

    def pick_formal(self):
        path = self.app.ui.filedialog.askopenfilename(parent=self.app.root, title="选择实际正式写入 XML",
                                          filetypes=[("PicoLITH XML", "*.xml")])
        if path:
            self.use_formal_path(path)

    def preview_pre(self):
        if self.app.busy:
            return
        from stm_preconditioning import build_preconditioning
        try:
            center = None
            if self.vars["center"].get().strip():
                parts = self.vars["center"].get().split(",")
                if len(parts) != 2:
                    raise ValueError("附近中心格式为 x,y")
                center = [_number(part, "附近中心") for part in parts]
            reference = self.vars["formal_bias"].get().strip()
            cycles = _number(self.vars["cycles"].get(), "往复次数")
            if not cycles.is_integer() or cycles < 1:
                raise ValueError("往复次数必须为正整数")
            plan = build_preconditioning(self.vars["formal_path"].get().strip(),
                _number(self.vars["pre_bias"].get(), "预运动 Bias (V)"), axis=self.vars["axis"].get(),
                distance_px=_number(self.vars["distance"].get(), "往复峰峰距离"),
                cycles=int(cycles), center_xy=center,
                formal_bias_v=_number(reference, "正式 Bias 参考值") if reference else None,
                anchor="center" if self.app.values["anchor"].get() == "中心点" else "first",
                row_axis="x" if self.app.values["row_axis"].get() == "Row 沿 X" else "y")
            self.pre_plan = plan
            self.pre_save.configure(state="normal")
            self.combined_save.configure(state="normal" if plan["combined_tree"] is not None else "disabled")
            reason = plan.get("combined_block_reason")
            text = f"{len(plan['points'])} 个预运动坐标；最后返回正式首点。\n" + ("合并文件可导出。" if not reason else "仅独立预运动可导出：" + reason)
            text += "\n低 Bias 无写入、实际频率及蠕变改善尚未验证。"
            if np.any(plan["points"] != np.round(plan["points"])):
                text += "\n预运动端点含小数；需核对 PicoLITH 小数支持，不自动取整改变距离。"
            self.pre_info.set(text)
            fig, axes, canvas, panel = self.pre_plot
            ax = axes[0]
            ax.clear()
            xy = np.asarray(plan["points"])
            ax.plot(xy[:, 0], xy[:, 1], "o-", label="预运动顺序", markersize=4)
            ax.plot(xy[-1, 0], xy[-1, 1], "r*", label="正式首点", markersize=12)
            # Zoom around the actual near-start motion; full-canvas limits
            # would collapse a small reciprocal trajectory into one dot.
            low, high = xy.min(axis=0), xy.max(axis=0)
            padding = .35 * max(float(np.ptp(xy, axis=0).max()), 6)
            ax.set_xlim(max(0, low[0] - padding), min(511, high[0] + padding))
            ax.set_ylim(min(511, high[1] + padding), max(0, low[1] - padding))
            ax.set_aspect("equal")
            ax.set_xlabel("原 XML X")
            ax.set_ylabel("原 XML Y")
            ax.set_title(f"{self.vars['axis'].get()} 往复 {int(cycles)} 次 · 峰峰距离 {self.vars['distance'].get()} 原 XML 单位")
            ax.legend()
            fig.tight_layout()
            canvas.draw_idle()
            self.app.preview_tabs.select(panel)
            self.app.append_log(text)
        except Exception as error:
            self._clear_pre()
            self._error("无法生成起点预运动", error)

    def save_pre(self, combined=False):
        if self.pre_plan is None:
            return
        from stm_preconditioning import export_preconditioning
        try:
            source = Path(self.vars["formal_path"].get())
            path = self.app.ui.filedialog.asksaveasfilename(parent=self.app.root, title="保存预运动 + 正式" if combined else "保存独立预运动",
                initialdir=str(source.parent), initialfile=source.stem + ("_conditioned.xml" if combined else "_premotion.xml"),
                defaultextension=".xml", filetypes=[("PicoLITH XML", "*.xml")])
            if not path:
                return
            self._output_path(path)
            pre_path = str(Path(path).with_name(Path(path).stem + "_premotion.xml")) if combined else path
            self._output_path(pre_path)
            report_path = Path(path).with_suffix(".premotion.json")
            self._output_path(report_path)
            export_preconditioning(self.pre_plan, pre_path, path if combined else None)
            report_path.write_text(json.dumps(self.pre_plan["report"], ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
            self.app.append_log(f"已导出预运动：{pre_path}" + (f"；合并正式：{path}" if combined else ""))
            self.app.append_log(f"参数和未验证事项记录：{report_path}")
        except Exception as error:
            self._error("无法导出预运动", error)
