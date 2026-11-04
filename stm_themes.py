"""Appearance-only Tk/ttk skins; scientific image and artist data stay intact."""
from __future__ import annotations

import json
from pathlib import Path
import tkinter as tk
from tkinter import ttk
import weakref


def _palette(bg, panel, panel_alt, fg, muted, accent, accent2, border,
             input_bg, button_fg, disabled_fg):
    return dict(bg=bg, panel=panel, panel_alt=panel_alt, fg=fg, muted=muted,
                accent=accent, accent2=accent2, border=border, input_bg=input_bg,
                selection_bg=accent, selection_fg=button_fg,
                button_fg=button_fg, disabled_fg=disabled_fg,
                figure_bg=panel, axes_bg="#ffffff", plot_fg="#202b38")


THEMES = {
    "霓虹脉冲": _palette("#080e1b", "#101b2b", "#17273c", "#e4efff", "#9aafc8",
                         "#46e5e0", "#f284dc", "#2a4059", "#0b1423", "#071b24", "#70839b"),
    "紫电夜行": _palette("#100c1e", "#1a142c", "#29203d", "#f0eaff", "#b5a8cf",
                         "#b99aff", "#ff8ecb", "#49365f", "#130e23", "#1a1030", "#8d7fa5"),
    "琥珀终端": _palette("#13120f", "#201e18", "#302b21", "#fff1d4", "#c2b494",
                         "#ffbf47", "#ffd780", "#51452d", "#181610", "#281c06", "#93876e"),
    "极地实验室": _palette("#eef4f8", "#ffffff", "#e3edf3", "#203446", "#566d7e",
                           "#007b96", "#7552a8", "#b7ccd8", "#f7fbfe", "#ffffff", "#8296a4"),
}


class ThemeManager:
    """Use ``on_change(name, palette)`` after a public apply, never during init.

    Preferences are optional and contain only ``{"appearance": {"theme": ...}}``.
    Supply an explicit preferences_path; unavailable/unwritable files are ignored.
    Register each Matplotlib figure once. Repaints after ax.clear are deferred and
    idempotent; they never change images, norms, lines, scatter colors or limits.
    """

    names = tuple(THEMES)
    default = "霓虹脉冲"

    def __init__(self, root, on_change=None, preferences_path=None):
        self.root = root
        self.on_change = on_change
        self.preferences_path = Path(preferences_path) if preferences_path is not None else None
        self.style = ttk.Style(root)
        self.name = self.default
        self.palette = dict(THEMES[self.default])
        self._figures = []
        self.root.bind("<Destroy>", self._destroy, add="+")
        initial = self.default
        if self.preferences_path is not None:
            try:
                saved = json.loads(self.preferences_path.read_text(encoding="utf-8"))
                candidate = saved.get("appearance", {}).get("theme")
                if candidate in self.names:
                    initial = candidate
            except (OSError, ValueError, AttributeError, TypeError):
                pass
        self.apply(initial, notify=False, persist=False)

    def apply(self, name, *, notify=True, persist=True):
        if name not in THEMES:
            raise ValueError(f"未知界面皮肤：{name}")
        self.name = name
        self.palette = dict(THEMES[name])
        if self.style.theme_use() != "clam":
            self.style.theme_use("clam")
        self._styles()
        self._options()
        self.refresh_widgets()
        for record in self._figures[:]:
            if record["figure"]() is None or not self._canvas_exists(record["canvas"]()):
                self._forget_figure(record)
                continue
            self._paint_figure(record["figure"]())
            self._paint_canvas(record["canvas"]())
            self._queue_draw(record)
        if notify and self.on_change is not None:
            self.on_change(self.name, dict(self.palette))
        if persist and self.preferences_path is not None:
            try:
                self.preferences_path.parent.mkdir(parents=True, exist_ok=True)
                self.preferences_path.write_text(
                    json.dumps({"appearance": {"theme": self.name}}, ensure_ascii=False, indent=2),
                    encoding="utf-8")
            except OSError:
                pass
        return dict(self.palette)

    def _styles(self):
        p, s = self.palette, self.style
        s.configure(".", background=p["panel"], foreground=p["fg"],
                    font=("Microsoft YaHei UI", 9), bordercolor=p["border"],
                    lightcolor=p["border"], darkcolor=p["border"], focuscolor=p["accent"])
        for style in ("TFrame", "TLabel", "TPanedwindow", "TSizegrip"):
            s.configure(style, background=p["panel"], foreground=p["fg"])
        for style in ("Header.TFrame", "Header.TLabel", "Status.TLabel"):
            s.configure(style, background=p["bg"], foreground=p["fg"])
        s.configure("Card.TFrame", background=p["panel_alt"])
        s.configure("Title.TLabel", font=("Microsoft YaHei UI", 21, "bold"), foreground=p["fg"], background=p["bg"])
        s.configure("Subtitle.TLabel", foreground=p["muted"], background=p["bg"])
        s.configure("Muted.TLabel", foreground=p["muted"])
        s.configure("Section.TLabel", font=("Microsoft YaHei UI", 11, "bold"), foreground=p["fg"])
        s.configure("Eyebrow.TLabel", font=("Consolas", 9, "bold"), foreground=p["accent"], background=p["bg"])
        s.configure("TButton", background=p["panel_alt"], foreground=p["fg"], padding=(10, 6), borderwidth=1)
        s.map("TButton", background=[("disabled", p["panel"]), ("pressed", p["border"]), ("active", p["border"])],
              foreground=[("disabled", p["disabled_fg"])], bordercolor=[("focus", p["accent"])])
        for style in ("Accent.TButton", "NavActive.TButton"):
            s.configure(style, background=p["accent"], foreground=p["button_fg"], bordercolor=p["accent"])
            s.map(style, background=[("disabled", p["panel_alt"]), ("pressed", p["accent2"]), ("active", p["accent2"])],
                  foreground=[("disabled", p["disabled_fg"]), ("!disabled", p["button_fg"])])
        s.configure("Secondary.TButton", foreground=p["accent2"])
        s.configure("Nav.TButton", background=p["panel"], foreground=p["muted"], padding=(10, 10), anchor="w")
        s.map("Nav.TButton", foreground=[("disabled", p["disabled_fg"]), ("active", p["fg"])],
              background=[("disabled", p["panel"]), ("active", p["panel_alt"])])
        s.configure("NavActive.TButton", padding=(10, 10), anchor="w")
        for style in ("TLabelframe", "Card.TLabelframe"):
            s.configure(style, background=p["panel"], bordercolor=p["border"], borderwidth=1)
            s.configure(style + ".Label", background=p["panel"], foreground=p["accent"])
        s.configure("TNotebook", background=p["bg"], borderwidth=0, tabmargins=(2, 4, 2, 0))
        s.configure("TNotebook.Tab", background=p["panel_alt"], foreground=p["muted"], padding=(10, 7))
        s.map("TNotebook.Tab", background=[("selected", p["panel"]), ("active", p["border"])],
              foreground=[("selected", p["accent"]), ("disabled", p["disabled_fg"])])
        s.configure("Shell.TNotebook", background=p["panel"], borderwidth=0, tabmargins=0)
        s.layout("Shell.TNotebook.Tab", [])
        for style in ("TEntry", "TCombobox", "TSpinbox"):
            s.configure(style, fieldbackground=p["input_bg"], background=p["panel_alt"],
                        foreground=p["fg"], insertcolor=p["accent"], selectbackground=p["selection_bg"],
                        selectforeground=p["selection_fg"], bordercolor=p["border"], padding=5,
                        arrowcolor=p["fg"])
            s.map(style, fieldbackground=[("disabled", p["panel_alt"]), ("readonly", p["input_bg"])],
                  foreground=[("disabled", p["disabled_fg"]), ("readonly", p["fg"])],
                  bordercolor=[("focus", p["accent"])], arrowcolor=[("disabled", p["disabled_fg"])])
        for style in ("TCheckbutton", "TRadiobutton"):
            s.configure(style, background=p["panel"], foreground=p["fg"], indicatorbackground=p["input_bg"])
            s.map(style, background=[("active", p["panel"])], foreground=[("disabled", p["disabled_fg"])],
                  indicatorbackground=[("selected", p["accent"]), ("disabled", p["panel_alt"])])
        s.configure("Treeview", background=p["input_bg"], fieldbackground=p["input_bg"], foreground=p["fg"],
                    bordercolor=p["border"], rowheight=27)
        s.map("Treeview", background=[("selected", p["selection_bg"])], foreground=[("selected", p["selection_fg"])])
        s.configure("Treeview.Heading", background=p["panel_alt"], foreground=p["fg"], relief="flat", padding=6)
        s.map("Treeview.Heading", background=[("active", p["border"])])
        for direction in ("Horizontal", "Vertical"):
            s.configure(direction + ".TScrollbar", background=p["border"], troughcolor=p["bg"],
                        bordercolor=p["bg"], arrowcolor=p["muted"], arrowsize=12)
            s.map(direction + ".TScrollbar", background=[("active", p["accent"])])
            s.configure(direction + ".TScale", background=p["accent"], troughcolor=p["input_bg"],
                        bordercolor=p["border"], sliderlength=18)
            s.configure(direction + ".TProgressbar", background=p["accent"], troughcolor=p["input_bg"])
        s.configure("TSeparator", background=p["border"])

    def _options(self):
        p = self.palette
        for klass in ("Text", "Listbox"):
            for key, value in {"background": p["input_bg"], "foreground": p["fg"],
                               "selectBackground": p["selection_bg"], "selectForeground": p["selection_fg"]}.items():
                self.root.option_add(f"*{klass}.{key}", value)
        self.root.option_add("*Text.insertBackground", p["accent"])
        self.root.option_add("*Canvas.background", p["panel"])
        for key, value in {"background": p["input_bg"], "foreground": p["fg"],
                           "selectBackground": p["selection_bg"], "selectForeground": p["selection_fg"]}.items():
            self.root.option_add(f"*TCombobox*Listbox.{key}", value)

    def refresh_widgets(self, widget=None):
        """Refresh an existing widget subtree without persistence or callbacks."""
        p = self.palette
        widget = self.root if widget is None else widget
        try:
            klass = widget.winfo_class()
            if klass in {"Tk", "Toplevel"}:
                widget.configure(background=p["bg"])
            elif klass == "Canvas":
                widget.configure(background=p["panel"], highlightbackground=p["border"])
            elif klass in {"Text", "Listbox", "Entry", "Spinbox"}:
                settings = dict(background=p["input_bg"], foreground=p["fg"],
                                selectbackground=p["selection_bg"], selectforeground=p["selection_fg"],
                                highlightbackground=p["border"], highlightcolor=p["accent"])
                if klass != "Listbox":
                    settings["insertbackground"] = p["accent"]
                widget.configure(**settings)
            elif klass in {"Frame", "Label", "LabelFrame", "Labelframe", "Button", "Checkbutton", "Radiobutton", "Menu"}:
                settings = dict(background=p["panel"])
                if klass != "Frame":
                    settings["foreground"] = p["fg"]
                if klass in {"Button", "Checkbutton", "Radiobutton", "Menu"}:
                    settings.update(activebackground=p["panel_alt"], activeforeground=p["fg"])
                widget.configure(**settings)
            elif klass == "TCombobox":
                popup = widget.tk.call("ttk::combobox::PopdownWindow", str(widget))
                widget.tk.call(str(popup) + ".f.l", "configure", "-background", p["input_bg"],
                               "-foreground", p["fg"], "-selectbackground", p["selection_bg"],
                               "-selectforeground", p["selection_fg"])
            children = widget.winfo_children()
        except tk.TclError:
            return
        for child in children:
            self.refresh_widgets(child)

    @staticmethod
    def _color(artist, property_name, value):
        from matplotlib.colors import to_rgba
        current = to_rgba(getattr(artist, "get_" + property_name)())
        target = to_rgba(value)
        if current[:3] == target[:3]:
            return False
        # Patch alpha may override the input color (notably legend framealpha).
        # Preserve it and compare RGB, so a translucent frame cannot loop redraws.
        getattr(artist, "set_" + property_name)((*target[:3], current[3]))
        return True

    def _paint_figure(self, figure):
        p = self.palette
        changed = self._color(figure, "facecolor", p["figure_bg"])
        if figure._suptitle is not None:
            changed |= self._color(figure._suptitle, "color", p["fg"])
        for ax in figure.axes:
            changed |= self._color(ax, "facecolor", p["axes_bg"])
            for title in (ax.title, ax._left_title, ax._right_title):
                changed |= self._color(title, "color", p["fg"])
            for text in ax.texts:
                if text.get_gid() == "theme-placeholder":
                    changed |= self._color(text, "color", p["plot_fg"] if ax.axison else p["fg"])
            for spine in ax.spines.values():
                changed |= self._color(spine, "edgecolor", "#aab9c5")
            for axis in (ax.xaxis, ax.yaxis):
                changed |= self._color(axis.label, "color", p["fg"])
                changed |= self._color(axis.offsetText, "color", p["fg"])
                for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                    for label in (tick.label1, tick.label2):
                        changed |= self._color(label, "color", p["fg"])
                    for line in (tick.tick1line, tick.tick2line):
                        changed |= self._color(line, "color", p["plot_fg"])
                        changed |= self._color(line, "markeredgecolor", p["plot_fg"])
            legend = ax.get_legend()
            if legend is not None:
                for label in [*legend.get_texts(), legend.get_title()]:
                    changed |= self._color(label, "color", p["plot_fg"])
                changed |= self._color(legend.get_frame(), "facecolor", p["axes_bg"])
                changed |= self._color(legend.get_frame(), "edgecolor", "#aab9c5")
        return changed

    def _paint_canvas(self, canvas):
        if hasattr(canvas, "get_tk_widget"):
            try:
                canvas.get_tk_widget().configure(background=self.palette["figure_bg"])
            except tk.TclError:
                pass

    @staticmethod
    def _canvas_exists(canvas):
        try:
            return canvas is not None and (not hasattr(canvas, "get_tk_widget")
                                           or bool(canvas.get_tk_widget().winfo_exists()))
        except tk.TclError:
            return False

    def register_figure(self, figure, canvas=None):
        canvas = figure.canvas if canvas is None else canvas
        for record in self._figures:
            if record["figure"]() is figure and record["canvas"]() is canvas:
                self.apply_figure(figure, canvas)
                return
        record = dict(figure=weakref.ref(figure), canvas=weakref.ref(canvas), after=None)
        manager = weakref.ref(self)

        def after_draw(event):
            current = manager()
            target = record["figure"]()
            if current is not None and target is not None and current._paint_figure(target):
                current._queue_draw(record)

        def after_close(event):
            current = manager()
            if current is not None:
                current._forget_figure(record)

        record["connection"] = canvas.mpl_connect("draw_event", after_draw)
        record["close_connection"] = canvas.mpl_connect("close_event", after_close)
        self._figures.append(record)
        self.apply_figure(figure, canvas)

    def apply_figure(self, figure, canvas=None):
        """Optional explicit repaint before drawing newly constructed axes."""
        self._paint_figure(figure)
        self._paint_canvas(figure.canvas if canvas is None else canvas)

    def _queue_draw(self, record):
        if record["after"] is not None or not self._canvas_exists(record["canvas"]()):
            return

        def redraw():
            record["after"] = None
            canvas = record["canvas"]()
            if self._canvas_exists(canvas):
                try:
                    canvas.draw_idle()
                except tk.TclError:
                    pass

        try:
            record["after"] = self.root.after_idle(redraw)
        except tk.TclError:
            pass

    def _forget_figure(self, record):
        if record["after"] is not None:
            try:
                self.root.after_cancel(record["after"])
            except tk.TclError:
                pass
            record["after"] = None
        canvas = record["canvas"]()
        if canvas is not None:
            canvas.mpl_disconnect(record["connection"])
            canvas.mpl_disconnect(record["close_connection"])
        if record in self._figures:
            self._figures.remove(record)

    def _destroy(self, event):
        if event.widget is self.root:
            for record in self._figures[:]:
                self._forget_figure(record)
