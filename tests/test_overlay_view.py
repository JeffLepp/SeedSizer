"""Regression checks for the results overlay's Tk zoom and pan controls.

Run with a graphical display: python3 -m unittest discover -s tests -v
"""
import tkinter as tk
import unittest

from PIL import Image, ImageDraw

from SeedSizer import _ZoomableOverlayView


class OverlayViewTests(unittest.TestCase):
    def setUp(self):
        try:
            self.root = tk.Tk()
        except tk.TclError as exc:
            self.skipTest(f"Tk display unavailable: {exc}")
        self.addCleanup(self.root.destroy)
        self.errors = []
        self.root.report_callback_exception = lambda *error: self.errors.append(error)
        self.root.geometry("800x600")
        self.viewer = _ZoomableOverlayView(self.root)
        self.viewer.pack(fill="both", expand=True)
        self.pump()
        image = Image.new("RGB", (3200, 2400), "#202830")
        draw = ImageDraw.Draw(image)
        draw.rectangle((1200, 900, 2000, 1500), fill="#2ecc71")
        self.viewer.set_image(image)
        self.pump()

    def pump(self):
        self.root.update_idletasks()
        self.root.update()
        self.assertEqual(self.errors, [], "Unexpected Tk callback exception")

    def test_wheel_zoom_anchors_the_point_under_the_cursor(self):
        self.viewer.actual_size_button.invoke()
        self.pump()
        canvas = self.viewer.canvas
        anchor = (canvas.winfo_width() // 3, canvas.winfo_height() // 3)
        before = self.viewer.source_point_at(*anchor)
        canvas.event_generate("<Button-4>", x=anchor[0], y=anchor[1])
        self.pump()
        self.assertGreater(self.viewer.scale, 1.0)
        after = self.viewer.source_point_at(*anchor)
        for old, new in zip(before, after):
            self.assertAlmostEqual(old, new, delta=2)
        scale = self.viewer.scale
        canvas.event_generate("<Button-5>", x=anchor[0], y=anchor[1])
        self.pump()
        self.assertLess(self.viewer.scale, scale)
        canvas.event_generate("<MouseWheel>", delta=120, x=anchor[0], y=anchor[1])
        self.pump()
        self.assertGreater(self.viewer.scale, 1.0)

    def test_drag_and_scrollbars_move_the_zoomed_image(self):
        self.viewer.actual_size_button.invoke()
        self.pump()
        canvas = self.viewer.canvas
        before_x, before_y = canvas.xview(), canvas.yview()
        canvas.event_generate("<ButtonPress-1>", x=300, y=250)
        canvas.event_generate("<B1-Motion>", x=180, y=150)
        canvas.event_generate("<ButtonRelease-1>", x=180, y=150)
        self.pump()
        self.assertGreater(canvas.xview()[0], before_x[0])
        self.assertGreater(canvas.yview()[0], before_y[0])
        canvas.xview_moveto(0.7)
        canvas.yview_moveto(0.7)
        self.pump()
        self.assertAlmostEqual(canvas.xview()[0], 0.7, delta=0.01)
        self.assertAlmostEqual(canvas.yview()[0], 0.7, delta=0.01)

    def test_buttons_fit_resize_and_close_zoom(self):
        fitted_scale = self.viewer.scale
        self.viewer.zoom_in_button.invoke()
        self.pump()
        self.assertGreater(self.viewer.scale, fitted_scale)
        self.viewer.zoom_out_button.invoke()
        self.pump()
        self.assertAlmostEqual(self.viewer.scale, fitted_scale)
        self.viewer.actual_size_button.invoke()
        self.pump()
        self.assertEqual(self.viewer.scale, 1.0)
        for _ in range(12):
            self.viewer.zoom_in_button.invoke()
        self.pump()
        self.assertEqual(self.viewer.scale, 8.0)
        # Close zoom must allocate only a viewport, not a 25,600-pixel-wide bitmap.
        self.assertLessEqual(self.viewer.photo.width(), self.viewer.canvas.winfo_width())
        self.assertLessEqual(self.viewer.photo.height(), self.viewer.canvas.winfo_height())
        self.viewer.fit_button.invoke()
        self.pump()
        self.assertTrue(self.viewer.fit_mode)
        self.assertEqual(self.viewer.canvas.xview(), (0.0, 1.0))
        self.assertEqual(self.viewer.canvas.yview(), (0.0, 1.0))
        self.root.geometry("1000x700")
        self.pump()
        self.assertGreater(self.viewer.scale, fitted_scale)


if __name__ == "__main__":
    unittest.main()
