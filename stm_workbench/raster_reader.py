"""Import exported TIFF/PNG images as scalar intensity without inventing units."""
from __future__ import annotations

import io
from pathlib import Path

import numpy as np
from PIL import Image, ImageOps
import tifffile


RGB_WEIGHTS = np.array([0.2126, 0.7152, 0.0722])


def _scalar(array, has_alpha=False):
    array = np.asarray(array)
    if array.ndim == 2:
        return array.astype(float), False
    if array.ndim != 3 or array.shape[-1] not in (2, 3, 4):
        raise ValueError("图片必须是灰度、RGB 或带透明度的图像。")
    if array.shape[-1] in (3, 4):
        rgb = array[..., :3].astype(float)
        # Preserve exact grayscale values when the three planes are identical.
        gray = (rgb[..., 0].copy() if np.array_equal(rgb[..., 0], rgb[..., 1])
                and np.array_equal(rgb[..., 1], rgb[..., 2]) else rgb @ RGB_WEIGHTS)
        converted = True
    else:
        gray, converted = array[..., 0].astype(float), False
    if has_alpha:
        gray[array[..., -1] == 0] = np.nan
    return gray, converted


def _pillow_page(image):
    if image.mode in ("P", "PA", "CMYK", "YCbCr", "HSV"):
        image = image.convert("RGBA" if "transparency" in image.info or image.mode == "PA" else "RGB")
    image = ImageOps.exif_transpose(image)
    return _scalar(np.asarray(image), image.mode in ("RGBA", "LA")), image.mode


def _orient(array, orientation):
    if orientation == 1:
        return array
    if orientation == 2:
        return array[:, ::-1]
    if orientation == 3:
        return array[::-1, ::-1]
    if orientation == 4:
        return array[::-1]
    if orientation == 5:
        return array.T
    if orientation == 6:
        return np.rot90(array, -1)
    if orientation == 7:
        return array.T[::-1, ::-1]
    if orientation == 8:
        return np.rot90(array, 1)
    raise ValueError("不支持此 TIFF 图像方向标记。")


def _item(data, converted, filename, index, count, source_format, detail):
    from .data_io import _channel
    warning = ("RGB 已按固定亮度权重合并为单通道图像强度；色表颜色不等于原始高度。"
               if converted else "读取的是导出图像数值，未获得原始 STM 高度标定。")
    metadata = {"source_format": source_format, "source_file": filename,
                "scale_source": "unknown", "data_kind": "intensity",
                "warning": warning + " DPI 不代表 STM 扫描尺寸。带比例尺或文字的区域会影响 FFT。",
                "rgb_conversion": {"method": "weighted_rgb", "weights": RGB_WEIGHTS.tolist(),
                                   "output": "float64"} if converted else None,
                "source_page": index, "page_count": count, **detail}
    title = Path(filename).stem + (f" · 第 {index+1} 页" if count > 1 else "")
    return _channel(data, None, None, "a.u.", title, metadata, index)


def read_raster(content, filename):
    from .data_io import MAX_PIXELS, _shape
    if Path(filename).suffix.lower() == ".png":
        with Image.open(io.BytesIO(content)) as image:
            if image.format != "PNG":
                raise ValueError("文件扩展名为 PNG，但内容不是 PNG。")
            _shape(*image.size)
            if getattr(image, "n_frames", 1) != 1:
                raise ValueError("动态图像不适用于单幅 STM 分析，请先导出单帧 PNG。")
            original_mode = image.mode
            (data, converted), _ = _pillow_page(image)
            return [_item(data, converted, filename, 0, 1, "PNG", {"source_mode": original_mode})]

    channels, total_pixels = [], 0
    with tifffile.TiffFile(io.BytesIO(content)) as tiff:
        count = len(tiff.pages)
        if not 1 <= count <= 32:
            raise ValueError("TIFF 页数须为 1–32；请按图像通道分文件导出。")
        for index, page in enumerate(tiff.pages):
            nx, ny = _shape(page.imagewidth, page.imagelength)
            total_pixels += nx * ny
            if total_pixels > MAX_PIXELS or page.samplesperpixel > 4:
                raise ValueError("TIFF 总像素或每像素分量超过支持范围。")
            orientation = int(page.tags["Orientation"].value) if "Orientation" in page.tags else 1
            photometric = int(page.photometric)
            converted = False
            # Numeric gray and RGB are read directly to retain 16/32-bit precision.
            direct = photometric in (0, 1, 2)
            try:
                if not direct:
                    raise ValueError("Use display decoder for palette/CMYK images")
                array = page.asarray()
                if "S" in page.axes and page.axes.index("S") != len(page.axes)-1:
                    array = np.moveaxis(array, page.axes.index("S"), -1)
                (data, converted) = _scalar(array, has_alpha=bool(page.extrasamples)
                                            and any(int(x) in (1, 2) for x in page.extrasamples))
                if photometric == 0:
                    if array.dtype.kind not in "bu":
                        raise ValueError("浮点 WhiteIsZero TIFF 的显示范围未定义。")
                    data = (1 if array.dtype.kind == "b" else np.iinfo(array.dtype).max) - data
                data = _orient(data, orientation)
                decoder = "tifffile"
            except (ValueError, ModuleNotFoundError) as exc:
                # Pillow's libtiff can decode common 8-bit JPEG/LZW files even when
                # optional tifffile codecs are absent. Never downcast high-bit RGB.
                if page.samplesperpixel > 1 and page.dtype.itemsize > 1:
                    raise ValueError("此高位深彩色 TIFF 缺少无损读取所需的解码器。") from exc
                with Image.open(io.BytesIO(content)) as image:
                    image.seek(index)
                    (data, converted), _ = _pillow_page(image)
                decoder = "Pillow"
            if data.shape not in ((ny, nx), (nx, ny)):
                raise ValueError("TIFF 页面维度与图像数据不匹配。")
            channels.append(_item(data, converted, filename, index, count, "TIFF",
                {"source_dtype": str(page.dtype), "source_orientation": orientation,
                 "source_photometric": photometric, "decoder": decoder}))
    return channels
