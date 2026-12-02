#!/usr/bin/env python
"""This script provides methods to test extract_features methods."""

import os
import unittest
from unittest.mock import patch
import matplotlib.pyplot as plt
import numpy as np
from hrvanalysis.plot import (plot_timeseries, plot_distrib, plot_poincare, plot_psd)


TEST_DATA_FILENAME = os.path.join(os.path.dirname(__file__), 'test_nn_intervals.txt')


def load_test_data(path):
    # Load test rr_intervals data
    with open(path, "r") as text_file:
        lines = text_file.readlines()
    nn_intervals = list(map(lambda x: int(x.strip()), lines))
    return nn_intervals


class ExtractFeaturesTestCase(unittest.TestCase):
    """Class for UniTests of different methods in extract_features module"""

    # def test_if_plot_timseries_does_not_send_an_error(self):
    #     nn_intervals = get_rr_interval_list_from_txt_file(TEST_DATA_FILENAME)
    #     plot_timeseries(nn_intervals, normalize=True)
    #
    # def test_if_plot_distrib_does_not_send_an_error(self):
    #     nn_intervals = get_rr_interval_list_from_txt_file(TEST_DATA_FILENAME)
    #     plot_distrib(nn_intervals)
    #
    # def test_if_plot_poincare_does_not_send_an_error(self):
    #     nn_intervals = get_rr_interval_list_from_txt_file(TEST_DATA_FILENAME)
    #     plot_poincare(nn_intervals)
    #
    # def test_if_plot_psd_does_not_send_an_error(self):
    #     nn_intervals = get_rr_interval_list_from_txt_file(TEST_DATA_FILENAME)
    #     plot_psd(nn_intervals, method="lomb")

    def test_plot_distrib_accepts_float_list_and_numpy_array(self):
        plt.switch_backend("Agg")
        float_list = [800.5, 810.2, 790.1, 805.8]
        int_list = [800, 810, 790, 805]
        inputs = (
            float_list,
            np.array(float_list),
            np.array(int_list),
            int_list,
        )
        with patch("hrvanalysis.plot.plt.show") as mock_show:
            for nn_intervals in inputs:
                with self.subTest(nn_intervals=type(nn_intervals).__name__):
                    plot_distrib(nn_intervals)
                    plt.close("all")
            self.assertEqual(mock_show.call_count, len(inputs))


if __name__ == '__main__':
    unittest.main()
