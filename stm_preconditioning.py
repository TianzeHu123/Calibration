"""Create low-bias motion near a formal PicoLITH start, without device access.

The XML recipes describe nominal settings, not verified timing or non-writing.
Formal primitives remain unchanged, including RectArray traversal definitions.
"""
from __future__ import annotations

from copy import deepcopy
import hashlib
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np

from stm_picolith import load_picolith


def _finite(value, name):
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name}必须是有限数值。") from exc
    if not np.isfinite(result):
        raise ValueError(f"{name}必须是有限数值。")
    return result


def _operation(color, name):
    matches = [child for child in color
               if child.tag == "Operation" and child.get("name") == name]
    if len(matches) != 1:
        raise ValueError(f"颜色 {color.get('id')} 必须包含唯一的 {name} Operation。")
    fields = (matches[0].text or "").split()
    if len(fields) != 2 or fields[0] not in {"Specified", "Unspecified"}:
        raise ValueError(f"{name} 必须采用已观察的 Specified/Unspecified 数值格式。")
    return matches[0], fields[0], _finite(fields[1], name)


def _signature(color):
    return ({key: value for key, value in color.attrib.items() if key != "id"},
            [(child.tag, child.attrib, (child.text or "").strip())
             for child in color if isinstance(child.tag, str)])


def _points(primitives, points, color_index):
    for x, y in points:
        point = ET.SubElement(primitives, "Point")
        ET.SubElement(point, "PointX").text = format(float(x), ".15g")
        ET.SubElement(point, "PointY").text = format(float(y), ".15g")
        ET.SubElement(point, "ColorIndex").text = str(color_index)


def build_preconditioning(formal_path, pre_bias_v, axis="X", distance_px=10,
                          cycles=1, center_xy=None, formal_bias_v=None,
                          anchor="first", row_axis="y"):
    """Return XML trees, preview points and a JSON-compatible operation report.

    X/Y mean axial back-and-forth motion. XY performs X then Y back-and-forth;
    ``distance_px`` is each selected axis's peak-to-peak distance. Every cycle
    ends at the formal first point. ColorIndex is interpreted as the observed
    zero-based slot in a canonical Color id=1..N table (at most six slots).
    A user's formal_bias_v supplies a reference for an Unspecified Bias only;
    it never edits the formal XML or makes that configuration mergeable.
    """
    pattern = load_picolith(formal_path, anchor=anchor, row_axis=row_axis)
    root = pattern.tree.getroot()
    table = [child for child in root.find("Colors") if isinstance(child.tag, str)]
    if not 1 <= len(table) <= 6 or any(
            color.tag != "Color" or color.get("id") != str(index + 1)
            for index, color in enumerate(table)):
        raise ValueError("仅支持最多6组、按 id=1..N 排列的已观察颜色表；不能追加第7色。")
    if any(index >= len(table) for index in pattern.color_indices):
        raise ValueError("正式图案的 ColorIndex 不在已有颜色表中。")
    if np.any(pattern.points < 0) or np.any(pattern.points > 511):
        raise ValueError("正式点阵有坐标超出共享画布0–511，请先完成可达范围调整。")
    axis = str(axis).upper()
    if axis not in {"X", "Y", "XY"}:
        raise ValueError("往复方向必须为 X、Y 或 XY。")
    distance = _finite(distance_px, "峰峰距离")
    if distance <= 0:
        raise ValueError("峰峰距离必须大于0。")
    if isinstance(cycles, (bool, np.bool_)) or not isinstance(cycles, (int, np.integer)) or cycles < 1:
        raise ValueError("往复次数必须是大于或等于1的整数。")
    first = pattern.points[0].copy()
    center = first.copy() if center_xy is None else np.asarray(center_xy, dtype=float)
    if center.shape != (2,) or not np.isfinite(center).all():
        raise ValueError("往复中心必须是两个有限坐标。")
    first_index = pattern.color_indices[0]
    first_color = table[first_index]
    _, bias_state, bias_value = _operation(first_color, "Bias")
    for name in ("Tip Potential", "Sample Potential"):
        if any(child.tag == "Operation" and child.get("name") == name for child in first_color):
            if _operation(first_color, name)[1] == "Specified":
                raise ValueError(f"起点颜色含显式 {name}，尚未验证它与 Bias 的关系，不能生成低偏压预运动。")
    if bias_state == "Specified":
        formal_bias = bias_value
        if formal_bias_v is not None and not np.isclose(
                _finite(formal_bias_v, "正式偏压参考值"), formal_bias, rtol=1e-12, atol=0):
            raise ValueError("正式偏压参考值与XML中显式 Bias 不一致。")
    elif formal_bias_v is None:
        raise ValueError("正式起点 Bias 为 Unspecified，不能将它解释为0 V；请输入实际正式偏压参考值。")
    else:
        formal_bias = _finite(formal_bias_v, "正式偏压参考值")
    pre_bias = _finite(pre_bias_v, "预运动偏压")
    if pre_bias == 0 or formal_bias == 0 or (pre_bias > 0) != (formal_bias > 0) or abs(pre_bias) >= abs(formal_bias):
        raise ValueError("预运动偏压必须与正式偏压同号，且绝对值严格更小；这不是无写入阈值证明。")
    pause = _operation(first_color, "Pause Time") if any(
        child.tag == "Operation" and child.get("name") == "Pause Time" for child in first_color) else None
    speed = _operation(first_color, "Scan Speed") if any(
        child.tag == "Operation" and child.get("name") == "Scan Speed" for child in first_color) else None
    cycle = []
    for selected_axis in axis:
        offset = np.array([distance / 2, 0]) if selected_axis == "X" else np.array([0, distance / 2])
        ends = [center - offset, center + offset]
        if tuple(format(float(value), ".15g") for value in ends[0]) == tuple(
                format(float(value), ".15g") for value in ends[1]):
            raise ValueError("往复距离在当前坐标精度下不能形成不同端点，请增大距离。")
        cycle.extend(ends)
        cycle.append(center.copy() if axis == "XY" and selected_axis == "X" else first.copy())
    points = np.vstack([first, *([point for _ in range(int(cycles)) for point in cycle])])
    if np.any(points < 0) or np.any(points > 511):
        raise ValueError("往复端点超出共享画布0–511，请减小距离或调整中心；不会自动裁剪轨迹。")

    low_color = deepcopy(first_color)
    _operation(low_color, "Bias")[0].text = "Specified " + format(pre_bias, ".15g")
    pre_tree = deepcopy(pattern.tree)
    pre_root = pre_tree.getroot()
    pre_colors = [child for child in pre_root.find("Colors") if isinstance(child.tag, str)]
    pre_colors[first_index].find("Operation[@name='Bias']").text = _operation(low_color, "Bias")[0].text
    pre_primitives = pre_root.find("Primitives")
    for child in list(pre_primitives):
        if isinstance(child.tag, str):
            pre_primitives.remove(child)
    _points(pre_primitives, points, first_index)

    used = set(pattern.color_indices)
    slot = next((index for index, color in enumerate(table)
                 if _signature(color) == _signature(low_color)), None)
    if slot is None:
        slot = next((index for index in range(len(table)) if index not in used), None)
    if slot is None and len(table) < 6:
        slot = len(table)
    block = None
    combined_tree = None
    slot_action = None
    if bias_state != "Specified":
        block = "正式首点 Bias 未显式指定，合并后会继承预运动低偏压；只能分开执行并手动恢复实际正式偏压。"
    elif slot is None:
        block = "6组颜色都被正式图案使用，且没有相同低偏压配方；不能增加第7组，只能导出单独预运动文件。"
    else:
        combined_tree = deepcopy(pattern.tree)
        combined_root = combined_tree.getroot()
        combined_colors = combined_root.find("Colors")
        low_color.set("id", str(slot + 1))
        if slot == len(table):
            slot_action = "append_within_six"
            combined_colors.append(low_color)
        elif _signature(table[slot]) != _signature(low_color):
            slot_action = "replace_unused_slot"
            old_color = [child for child in combined_colors if isinstance(child.tag, str)][slot]
            insertion = list(combined_colors).index(old_color)
            combined_colors.remove(old_color)
            combined_colors.insert(insertion, low_color)
        else:
            slot_action = "reuse_identical_recipe"
        original_primitives = combined_root.find("Primitives")
        prepend = ET.Element("Primitives")
        _points(prepend, points, slot)
        for index, point in enumerate(prepend):
            original_primitives.insert(index, point)

    report = {
        "source_path": str(pattern.source_path),
        "source_sha256": hashlib.sha256(pattern.source_path.read_bytes()).hexdigest(),
        "axis": axis, "distance_peak_to_peak_canvas_units": distance, "cycles": int(cycles),
        "center_xy": center.tolist(), "formal_first_xy": first.tolist(),
        "formal_first_color_index": first_index, "pre_color_index": first_index,
        "combined_pre_color_index": slot if combined_tree is not None else None,
        "combined_color_slot_action": slot_action,
        "combined_replaced_unused_color_xml": ET.tostring(table[slot], encoding="unicode")
        if slot_action == "replace_unused_slot" else None,
        "formal_bias_v": formal_bias, "formal_bias_source": "XML" if bias_state == "Specified" else "user_reference",
        "pre_bias_v": pre_bias, "points_per_cycle": len(cycle), "pre_point_count": len(points),
        "formal_point_count": len(pattern.points),
        "formal_first_adjacent_step_canvas_units": (pattern.points[1] - first).tolist()
        if len(pattern.points) > 1 else None,
        "nominal_pause_operation": None if pause is None else {"state": pause[1], "value": pause[2], "unit": "s"},
        "nominal_speed_operation": None if speed is None else {"state": speed[1], "value": speed[2], "unit": "um/s"},
        "nominal_pause_sum_s": len(points) * pause[2] if pause and pause[1] == "Specified" and pause[2] >= 0 else None,
        "formal_primitives_preserved": True, "formal_used_colors_preserved": True,
        "combined_block_reason": block,
        "entry": "先执行低偏压的正式首点；从执行前未知针尖位置到该点的入场距离及Bias生效先后未验证。",
        "return": "每循环最后一点回到正式首点；该返回段和所有预运动点保留起点颜色的速度与点停留配方。",
        "handoff": "合并文件在返回首点后由正式首点显式恢复原Bias。分开文件需操作者核对/恢复正式Bias后再运行原正式文件；文件切换间隔未知，不等价于连续衔接。",
        "extra_wait": "未新增稳定等待或Z/反馈操作；重复首点仍执行保留的Pause Time，实际切换/移动耗时未知。",
        "xy_definition": "XY为先X后Y往复，每轴峰峰距离相同；X往复后经过中心，Y往复后回正式首点。",
        "frequency_matching_validated": False, "hardware_nonwriting_validated": False,
        "physical_creep_compensation_validated": False,
        "pre_points_have_noninteger_coordinates": bool(np.any(points != np.round(points))),
        "picolith_decimal_coordinate_support_validated": False,
        "warnings": list(pattern.warnings) + [
            "按观察到的0-based ColorIndex对应id=1..N颜色槽；仍需在当前PicoLITH导入预览核对。",
            "低偏压不能保证不写入；没有自动撤针保护，Bias何时相对移动生效尚未实机验证。",
            "距离按原XML/共享画布坐标，不能直接当作nm；保留配方不能证明预运动与任意正式轨迹频率相同。",
            "预运动改变了正式开始前的运动历史；其对蠕变的实际效果需要再次写入/读回验证。",
        ],
    }
    if report["pre_points_have_noninteger_coordinates"]:
        report["warnings"].append("预运动含小数坐标，当前PicoLITH的小数支持尚未验证；未量化坐标，以免改变往复距离。")
    return {"source_path": pattern.source_path, "points": points, "pre_tree": pre_tree,
            "combined_tree": combined_tree, "combined_block_reason": block, "report": report}


def _same_path(first, second):
    return first == second or (first.exists() and second.exists() and first.samefile(second))


def export_preconditioning(plan, pre_path, combined_path=None):
    """Save new XML files only; never start PicoLITH or overwrite the source."""
    source = Path(plan["source_path"]).resolve()
    pre = Path(pre_path).resolve()
    combined = None if combined_path is None else Path(combined_path).resolve()
    if combined is not None and plan["combined_tree"] is None:
        raise ValueError(plan["combined_block_reason"])
    if _same_path(pre, source) or (combined is not None and _same_path(combined, source)):
        raise ValueError("不能覆盖正式输入XML原文件，请另存预运动/合并文件。")
    if combined is not None and _same_path(pre, combined):
        raise ValueError("预运动与合并输出必须使用不同文件。")
    if hashlib.sha256(source.read_bytes()).hexdigest() != plan["report"]["source_sha256"]:
        raise ValueError("正式源文件在生成方案后已变化，请重新读取并生成方案。")
    plan["pre_tree"].write(pre, encoding="utf-8", xml_declaration=True)
    if combined is not None:
        plan["combined_tree"].write(combined, encoding="utf-8", xml_declaration=True)
    return {"pre_path": pre, "combined_path": combined}
