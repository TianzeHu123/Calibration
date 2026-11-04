"""Numerical target scaling checks; these are not physical STM validation."""
from copy import deepcopy
import unittest
from unittest.mock import patch

import numpy as np

from stm_target_scaling import fit_targets_to_canvas, scale_targets


def calibration(shape=(512, 512), gain=1., shift=(0., 0.), quadratic=False):
    """An independent, specified command/read model with full-frame support."""
    h, w = shape
    center = np.array([(w-1)/2, (h-1)/2])
    xx, yy = np.meshgrid(np.linspace(0, w-1, 5), np.linspace(0, h-1, 5))
    plan = np.column_stack((xx.ravel(), yy.ravel()))
    model = dict(schema_version=1, direction="command-to-read",
                 model_type="quadratic" if quadratic else "affine",
                 cp=center.tolist(), cr=(center+shift).tolist(),
                 scale=center.tolist(), A=(np.eye(2)*gain).tolist(),
                 B=[[12., 3., 0.], [0., -2., 8.]] if quadratic else np.zeros((2, 3)).tolist(),
                 domain_px=[0., 0., float(w-1), float(h-1)])
    return dict(model_data=model, plan_points=plan, target_points=plan.copy(),
                corrected_points=plan.copy(), inlier_plan_indices=np.arange(len(plan)),
                plan_center=center.copy(), read_center=center+shift,
                rmse_px=.25, n_plan=len(plan), inliers=len(plan),
                validation=dict(model_blockers=[], physical_validation=False,
                    spatial_support=dict(spread_ok=True, hull_equations=[[-1., 0., 0.],
                        [1., 0., 1.-w], [0., -1., 0.], [0., 1., 1.-h]],
                        extrapolation_margin_px=0.)))


def truth(points, result):
    """Evaluate this fixture's formula without the application's forward code."""
    model = result["model_data"]
    center = np.array(model["cp"])
    offset = np.asarray(points)-center
    read = offset * model["A"][0][0] + np.array(model["cr"])
    if model["model_type"] == "quadratic":
        u, v = (offset / center).T
        read[:, 0] += 12*u*u + 3*u*v
        read[:, 1] += -2*u*v + 8*v*v
    return read


class TargetScalingTests(unittest.TestCase):
    def test_scale_keeps_bounding_center_order_and_source(self):
        source = np.array([[400., 390.], [100., 200.], [250., 120.]])
        before = source.copy()
        scaled = scale_targets(source, .4)
        center = np.array([250., 255.])
        np.testing.assert_allclose(scaled, center+.4*(source-center))
        np.testing.assert_array_equal(source, before)
        full = scale_targets(source, 1.)
        np.testing.assert_array_equal(full, source)
        self.assertFalse(np.shares_memory(full, source))

    def test_invalid_input_is_not_silently_repaired(self):
        for points in ([], [[1, 2, 3]], [[1, np.nan]], [[1, 2], [1, 2]]):
            with self.subTest(points=points), self.assertRaises(ValueError):
                scale_targets(points, .5)
        for factor in (0, -1, 1.1, np.nan, np.inf):
            with self.subTest(scale=factor), self.assertRaises(ValueError):
                scale_targets([[1, 2]], factor)

    def test_in_bounds_target_is_unchanged(self):
        points = [[10., 10.], [500., 400.], [280., 200.]]
        output = fit_targets_to_canvas(calibration(), points, quantize=np.round,
                                       quantization_step_px=[1., 1.])
        self.assertEqual(output["scale"], 1.)
        self.assertEqual(output["evaluations"], 1)
        np.testing.assert_array_equal(output["target_points"], points)
        self.assertTrue(output["assessment"]["allowed"])

    def test_oversized_target_is_scaled_to_readback_canvas(self):
        points = np.array([[-100., -100.], [611., 611.], [0., 400.]])
        output = fit_targets_to_canvas(calibration(), points)
        self.assertAlmostEqual(output["scale"], 511./711., places=6)
        self.assertTrue(np.all(output["target_points"] >= 0))
        self.assertTrue(np.all(output["target_points"] <= 511))
        np.testing.assert_allclose(output["center"], [255.5, 255.5])

    def test_percentage_roundtrip_keeps_strict_canvas_bounds(self):
        points = np.array([[-134.01599999999996, -134.01599999999996],
                           [645.016, 645.016]])
        output = fit_targets_to_canvas(calibration(), points)
        percentage_text = format(output["scale_percent"], ".17g")
        applied = scale_targets(points, float(percentage_text) / 100.)
        np.testing.assert_array_equal(applied, output["target_points"])
        self.assertTrue(np.all(applied >= 0))
        self.assertTrue(np.all(applied <= 511))

    def test_target_inside_canvas_but_inverse_outside_is_reduced(self):
        points = np.array([[55.5, 55.5], [455.5, 455.5]])
        output = fit_targets_to_canvas(calibration(gain=.6), points,
                                       quantize=np.round, quantization_step_px=[1, 1])
        self.assertLessEqual(output["scale"], .7665)
        self.assertGreater(output["scale"], .7665-1e-4)
        self.assertTrue(np.all(output["fit"]["corrected_points"] >= 0))
        self.assertTrue(np.all(output["fit"]["corrected_points"] <= 511))
        np.testing.assert_allclose(truth(output["fit"]["corrected_points"], calibration(gain=.6)),
                                   output["target_points"], atol=1e-8)

    def test_translation_changes_scale_limit_without_moving_center(self):
        points = np.array([[155.5, 155.5], [355.5, 355.5]])
        output = fit_targets_to_canvas(calibration(shift=(200, 0)), points)
        self.assertLessEqual(output["scale"], .555)
        self.assertGreater(output["scale"], .555-1e-4)
        np.testing.assert_allclose(output["target_points"].mean(axis=0), [255.5, 255.5])

    def test_quadratic_inverse_preserves_scaled_readback_geometry(self):
        model = calibration(gain=.75, quadratic=True)
        points = np.array([[500., 495.], [11., 16.], [260., 270.], [150., 330.]])
        output = fit_targets_to_canvas(model, points)
        self.assertLess(output["scale"], 1.)
        np.testing.assert_allclose(output["target_points"], scale_targets(points, output["scale"]))
        np.testing.assert_allclose(truth(output["fit"]["corrected_points"], model),
                                   output["target_points"], atol=1e-4)
        self.assertTrue(output["fit"]["export_allowed"])
        self.assertTrue(output["assessment"]["allowed"])

    def test_scaling_cannot_move_single_point(self):
        model = calibration(shift=(200, 0))
        with self.assertRaisesRegex(ValueError, "单点缩放不会改变位置"):
            fit_targets_to_canvas(model, [[100., 200.]])
        output = fit_targets_to_canvas(model, [[300., 200.]])
        self.assertEqual(output["scale"], 1.)

    def test_center_outside_canvas_is_not_recentered(self):
        with self.assertRaisesRegex(ValueError, "中心已在画布外"):
            fit_targets_to_canvas(calibration(), [[-300, 200], [-100, 300]])

    def test_unreachable_center_has_no_automatic_translation(self):
        with self.assertRaisesRegex(ValueError, "未找到可导出的缩小比例"):
            fit_targets_to_canvas(calibration(shift=(600, 0)), [[100., 100.], [400., 400.]])

    def test_center_on_boundary_cannot_fit_nonzero_extent(self):
        with self.assertRaisesRegex(ValueError, "中心位于画布边缘"):
            fit_targets_to_canvas(calibration(), [[-10., 10.], [10., 20.]])

    def test_duplicate_and_quantized_collisions_stay_blocked(self):
        with self.assertRaisesRegex(ValueError, "重复"):
            fit_targets_to_canvas(calibration(), [[200., 200.], [200., 200.]])
        with self.assertRaisesRegex(ValueError, "重复"):
            fit_targets_to_canvas(calibration(), [[255.1, 255.1], [255.2, 255.2]],
                                  quantize=np.round, quantization_step_px=[1, 1])

    def test_integer_collision_gaps_do_not_require_monotonic_feasibility(self):
        points = np.array([[100.05, 100.], [100.45, 100.], [300., 300.]])
        for scale in (1., .99):
            rounded = np.round(scale_targets(points, scale))
            self.assertLess(len(np.unique(rounded, axis=0)), len(points))
        output = fit_targets_to_canvas(calibration(), points, quantize=np.round,
                                       quantization_step_px=[1, 1])
        self.assertGreater(output["scale"], .99)
        self.assertLess(output["scale"], 1.)
        self.assertEqual(len(np.unique(np.round(output["fit"]["corrected_points"]), axis=0)), 3)

    def test_quadratic_observation_support_still_restricts_scaled_targets(self):
        model = calibration(quadratic=True)
        model["validation"]["spatial_support"]["hull_equations"] = [
            [-1., 0., 100.], [1., 0., -411.], [0., -1., 100.], [0., 1., -411.]]
        output = fit_targets_to_canvas(model, [[20., 20.], [491., 491.], [300., 200.]])
        commands = output["fit"]["corrected_points"]
        self.assertLess(output["scale"], .8)
        self.assertTrue(np.all(commands >= 100.-1e-6))
        self.assertTrue(np.all(commands <= 411.+1e-6))
        self.assertEqual(output["assessment"]["outside_support_count"], 0)

    def test_invalid_calibration_cannot_be_validated_by_scaling(self):
        model = calibration()
        model["validation"]["model_blockers"] = ["空间留出验证未通过"]
        with self.assertRaisesRegex(ValueError, "空间留出验证未通过"):
            fit_targets_to_canvas(model, [[100., 100.], [400., 400.]])
        model["validation"]["model_blockers"] = []
        model["validation"]["spatial_support"]["spread_ok"] = False
        with self.assertRaisesRegex(ValueError, "空间分布不足"):
            fit_targets_to_canvas(model, [[100., 100.], [400., 400.]])

    def test_calibration_and_original_target_are_not_mutated_or_refitted(self):
        model = calibration(gain=.7)
        source = np.array([[30., 30.], [481., 481.], [200., 100.]])
        original_model, original_source = deepcopy(model), source.copy()
        with patch("stm_nonlinear._fit", side_effect=AssertionError("calibration was refitted")), \
                patch("stm_calibration.calibrate_once", side_effect=AssertionError("calibration was rerun")):
            output = fit_targets_to_canvas(model, source)
        for key in ("plan_points", "target_points", "corrected_points", "inlier_plan_indices",
                    "plan_center", "read_center"):
            np.testing.assert_array_equal(model[key], original_model[key])
        for key in ("model_data", "validation", "rmse_px", "inliers", "n_plan"):
            self.assertEqual(model[key], original_model[key])
        np.testing.assert_array_equal(output["fit"]["plan_points"], original_model["plan_points"])
        self.assertEqual(output["fit"]["model_data"], original_model["model_data"])
        self.assertEqual(output["fit"]["validation"]["spatial_support"],
                         original_model["validation"]["spatial_support"])
        np.testing.assert_array_equal(source, original_source)

    def test_nonsquare_canvas_with_custom_origin_and_y_axis(self):
        model = calibration(shape=(256, 768), gain=.8)
        points = np.array([[20., 20.], [747., 235.], [300., 200.]])
        origin = np.array([17., 29.])
        step = np.array([.5, 1.2])
        sign = np.array([1., -1.])

        def quantize(commands):
            return np.round((commands-origin)*sign/step)*step*sign+origin

        output = fit_targets_to_canvas(model, points, quantize=quantize,
                                       quantization_step_px=step)
        actual = quantize(output["fit"]["corrected_points"])
        self.assertTrue(np.all(actual >= 0))
        self.assertTrue(np.all(actual <= [767, 255]))
        self.assertTrue(output["assessment"]["allowed"])
        np.testing.assert_allclose(output["center"], [383.5, 127.5])

    def test_rounding_is_checked_with_its_real_origin_not_only_step(self):
        model = calibration()
        points = np.array([[1., 1.], [510., 510.]])

        def quantize(commands):
            return np.round((commands-2.)/10.)*10.+2.

        output = fit_targets_to_canvas(model, points, quantize=quantize,
                                       quantization_step_px=[10., 10.])
        self.assertLess(output["scale"], 1.)
        self.assertTrue(np.all(quantize(output["fit"]["corrected_points"]) <= 511))

    def test_bad_quantization_contract_is_rejected(self):
        for step in ([1.], [-1., 0.], [np.nan, 1.]):
            with self.subTest(step=step), self.assertRaises(ValueError):
                fit_targets_to_canvas(calibration(), [[100., 200.]], quantize=np.round,
                                      quantization_step_px=step)
        with self.assertRaisesRegex(ValueError, "实际坐标取整函数"):
            fit_targets_to_canvas(calibration(), [[100., 200.]], quantization_step_px=[1., 1.])

    def test_stale_inverse_blockers_are_replaced_by_new_inverse(self):
        model = calibration(gain=.6)
        model["validation"]["target_inverse_blockers"] = ["旧目标无法求逆"]
        output = fit_targets_to_canvas(model, [[10., 10.], [501., 501.]])
        self.assertTrue(output["fit"]["export_allowed"])
        self.assertEqual(output["fit"]["validation"]["target_inverse_blockers"], [])
        self.assertEqual(model["validation"]["target_inverse_blockers"], ["旧目标无法求逆"])


if __name__ == "__main__":
    unittest.main()
