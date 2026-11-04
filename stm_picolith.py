"""Read the observed PicoLITH Point/RectArray XML dialect without assigning nm units.

Array anchor and row axis are user-selected interpretations. The examples do not
document the instrument's array traversal, coordinate units, or decimal support.
"""
from __future__ import annotations

from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np


@dataclass
class PicoLithPattern:
    tree: ET.ElementTree
    points: np.ndarray
    color_indices: list[int]
    source_path: Path
    anchor: str = "first"
    row_axis: str = "y"
    warnings: tuple[str, ...] = ()


def _children(element: ET.Element) -> list[ET.Element]:
    return [child for child in element if isinstance(child.tag, str)]


def _fields(element: ET.Element, names: set[str]) -> dict[str, ET.Element]:
    children = _children(element)
    if len(children) != len(names) or {child.tag for child in children} != names:
        raise ValueError(f"{element.tag} 字段不完整或包含未支持字段，不能安全导出。")
    return {child.tag: child for child in children}


def _number(element: ET.Element) -> float:
    try:
        value = float(element.text or "")
    except ValueError as exc:
        raise ValueError(f"{element.tag} 必须是有效数字。") from exc
    if not np.isfinite(value):
        raise ValueError(f"{element.tag} 不能是 NaN 或无穷大。")
    return value


def _integer(element: ET.Element, minimum: int) -> int:
    value = _number(element)
    if not value.is_integer() or value < minimum:
        raise ValueError(f"{element.tag} 必须是大于或等于 {minimum} 的整数。")
    return int(value)


def _point(element: ET.Element) -> tuple[np.ndarray, int]:
    fields = _fields(element, {"PointX", "PointY", "ColorIndex"})
    xy = np.array([_number(fields["PointX"]), _number(fields["PointY"])])
    return xy, _integer(fields["ColorIndex"], 0)


def load_picolith(path, anchor: str = "first", row_axis: str = "y") -> PicoLithPattern:
    """Expand point arrays in XML order, with row index as the outer loop.

    ``first`` treats Point as the first corner; ``center`` treats it as the
    array center. ``row_axis`` identifies the axis advanced by RowDistance.
    None of these interpretations are a manufacturer-verified execution order.
    """
    if anchor not in {"first", "center"}:
        raise ValueError("数组锚点必须是 first 或 center。")
    if row_axis not in {"x", "y"}:
        raise ValueError("数组行方向必须是 x 或 y。")
    source_path = Path(path).resolve()
    try:
        parser = ET.XMLParser(target=ET.TreeBuilder(insert_comments=True, insert_pis=True))
        tree = ET.parse(source_path, parser=parser)
    except ET.ParseError as exc:
        raise ValueError(f"PicoLITH XML 解析失败：{exc}") from exc
    root = tree.getroot()
    if root.tag != "LithographyExperiment":
        raise ValueError("文件根节点必须是 LithographyExperiment。")
    if len(root.findall("Primitives")) != 1 or len(root.findall("Colors")) != 1:
        raise ValueError("文件必须包含唯一的 Primitives 和 Colors 节点。")
    points, colors = [], []
    has_array = False
    for primitive in _children(root.find("Primitives")):
        if primitive.tag == "Point":
            xy, color = _point(primitive)
            points.append(xy)
            colors.append(color)
        elif primitive.tag == "RectArray":
            has_array = True
            fields = _fields(primitive, {"RowNumber", "ColNumber", "RowDistance", "ColDistance", "Point"})
            rows = _integer(fields["RowNumber"], 1)
            cols = _integer(fields["ColNumber"], 1)
            row_distance = _number(fields["RowDistance"])
            col_distance = _number(fields["ColDistance"])
            origin, color = _point(fields["Point"])
            row_values = np.arange(rows, dtype=float)
            col_values = np.arange(cols, dtype=float)
            if anchor == "center":
                row_values -= (rows - 1) / 2
                col_values -= (cols - 1) / 2
            for row in row_values:
                for col in col_values:
                    offset = [col * col_distance, row * row_distance]
                    if row_axis == "x":
                        offset.reverse()
                    points.append(origin + offset)
                    colors.append(color)
        else:
            raise ValueError(f"暂不支持图元 {primitive.tag}；为避免丢失写入动作，已停止导入。")
    if not points:
        raise ValueError("PicoLITH 文件中没有可用的点。")
    warnings = ("XML 未声明长度单位；原生坐标不能直接视为 nm。",)
    if has_array:
        warnings += ("RectArray 按所选锚点和行方向展开，采用逐行顺序；原始执行顺序尚未在 PicoLITH 核验。",)
    return PicoLithPattern(tree, np.asarray(points, dtype=float), colors, source_path, anchor, row_axis, warnings)


def write_picolith(pattern: PicoLithPattern, points, path, color_indices=None) -> Path:
    """Write independent Point primitives while preserving the operation template.

    Pass color_indices when replacing the template with a different point count.
    Noninteger coordinates remain decimals; PicoLITH import must be validated
    for the user's version before treating those coordinates as executable.
    """
    destination = Path(path).resolve()
    same_file = destination == pattern.source_path
    if destination.exists() and pattern.source_path.exists():
        same_file = same_file or destination.samefile(pattern.source_path)
    if same_file:
        raise ValueError("不能覆盖输入的 PicoLITH 原文件，请另存为新的 XML 文件。")
    xy = np.asarray(points, dtype=float)
    if xy.ndim != 2 or xy.shape[1] != 2 or len(xy) == 0 or not np.isfinite(xy).all():
        raise ValueError("导出坐标必须是非空、有限的 N×2 数组。")
    colors = pattern.color_indices if color_indices is None else list(color_indices)
    if len(colors) != len(xy):
        raise ValueError("导出点数与颜色索引数量不同，请为每个点指定颜色索引。")
    if any(not isinstance(color, (int, np.integer)) or color < 0 for color in colors):
        raise ValueError("颜色索引必须是非负整数。")
    output_tree = deepcopy(pattern.tree)
    primitives = output_tree.getroot().find("Primitives")
    # The whole root/Colors tree is copied. Only supported geometry is replaced.
    for child in list(primitives):
        if isinstance(child.tag, str):
            primitives.remove(child)
    for (x, y), color in zip(xy, colors):
        point = ET.SubElement(primitives, "Point")
        ET.SubElement(point, "PointX").text = format(float(x), ".15g")
        ET.SubElement(point, "PointY").text = format(float(y), ".15g")
        ET.SubElement(point, "ColorIndex").text = str(int(color))
    output_tree.write(destination, encoding="utf-8", xml_declaration=True)
    return destination
