import unittest

from dimensional import Dimension, data_collapse


def compare(*runs):
    length = Dimension(L=1)
    return data_collapse(runs, dict(x=length, y=length, L=length),
                         x="x", y="y", scales=["L"])


def run(length, *points):
    return [dict(x=x, y=y, L=length) for x, y in points]


class TestCollapse(unittest.TestCase):
    def test_interpolation(self):
        result = compare(run(1, (2, 4), (0, 0)), run(2, (0, 0), (2, 4), (4, 8)))
        self.assertEqual(result.x_group, {"x": 1, "L": -1})
        self.assertEqual(result.curves[1][-1], (2, 4))
        self.assertEqual(result.rmse, 0)

    def test_offset_on_overlap(self):
        self.assertEqual(compare(run(1, (0, 0), (2, 2)),
                                 run(2, (2, 4), (6, 8))).rmse, 1)

    def test_invalid(self):
        first = run(1, (0, 0), (1, 1))
        for other in [run(0, (0, 0), (1, 1)), run(1, (2, 2), (3, 3)),
                      run(1, (0, 1), (0, 2)), run(1, (0, 0), (1, float("nan")))]:
            with self.assertRaises(ValueError):
                compare(first, other)
