"""Float-preserving, pixel-area import downsampling with conservative masks."""
from __future__ import annotations

import numpy as np
from scipy.sparse import csr_matrix


def _area_weights(input_length: int, output_length: int) -> csr_matrix:
    """Output pixel averages of piecewise-constant input pixel footprints.

    Integer endpoints in units of 1/output_length avoid spurious tiny overlaps
    at mathematically exact pixel boundaries. Each matrix row sums to one.
    """
    positions, weights, indptr = [], [], [0]
    for out in range(output_length):
        left, right = out * input_length, (out + 1) * input_length
        start = left // output_length
        stop = (right + output_length - 1) // output_length
        indices = np.arange(start, stop, dtype=np.int32)
        overlap = np.minimum(right, (indices.astype(np.int64) + 1) * output_length)
        overlap -= np.maximum(left, indices.astype(np.int64) * output_length)
        positions.append(indices)
        weights.append(overlap.astype(float) / input_length)
        indptr.append(indptr[-1] + indices.size)
    return csr_matrix((np.concatenate(weights), np.concatenate(positions), np.asarray(indptr)),
                      shape=(output_length, input_length))


def resize_channel(channel: dict, max_dimension: int = 512) -> dict:
    """Reduce a channel's longest side while retaining its full physical field.

    No enlargement or 8-bit display conversion is performed. Short-side rounding
    can change the pixel aspect ratio slightly; updating each sampling interval
    separately preserves both physical scan dimensions exactly. A contributing
    invalid input pixel makes the entire corresponding output pixel invalid.
    """
    data = np.asarray(channel["data"], dtype=np.float64)
    height, width = data.shape
    longest = max(height, width)
    if longest <= max_dimension:
        return channel
    out_height = max(1, (height * max_dimension + longest // 2) // longest)
    out_width = max(1, (width * max_dimension + longest // 2) // longest)
    wy = _area_weights(height, out_height)
    wx = _area_weights(width, out_width)
    valid = np.isfinite(data)
    values = data if valid.all() else np.where(valid, data, 0.0)
    output = wy @ (wx @ values.T).T
    if not valid.all():
        invalid_contribution = wy @ (wx @ (~valid).astype(float).T).T
        output[invalid_contribution > 0] = np.nan
    result = dict(channel)
    result["data"] = output
    dx, dy = channel.get("dx_nm"), channel.get("dy_nm")
    result["dx_nm"] = None if dx is None else dx * width / out_width
    result["dy_nm"] = None if dy is None else dy * height / out_height
    result["metadata"] = dict(channel.get("metadata") or {})
    result["metadata"]["import_resize"] = {
        "original_shape": [height, width], "output_shape": [out_height, out_width],
        "method": "pixel_area_overlap_average;conservative_invalid_mask",
        "max_dimension": max_dimension,
        "original_dx_nm": dx, "original_dy_nm": dy,
    }
    result["metadata"]["invalid_pixels"] = int(np.count_nonzero(~np.isfinite(output)))
    return result
