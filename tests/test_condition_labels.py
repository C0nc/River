"""Regression tests for condition labels in matched spatial slices."""

import unittest

import numpy as np
import pandas as pd
from numpy.testing import assert_array_equal

from river.preprocess import get_the_feature


class Matrix(np.ndarray):
    def toarray(self):
        return np.asarray(self)


class Slice:
    """Small AnnData stand-in supporting positional rows and named genes."""

    def __init__(self, ids, obs):
        self.X = ids[:, None].view(Matrix)
        self.var_names = pd.Index(["gene"])
        self.obs = obs
        self.obsm = {"spatial": np.column_stack((ids, -ids))}
        self.n_obs = len(ids)

    def __getitem__(self, key):
        rows, genes = key
        if list(genes) != ["gene"]:
            raise KeyError(genes)
        return Slice(self.X[rows, 0], self.obs.iloc[rows])


def make_slice(start, conditions):
    ids = np.arange(start, start + len(conditions))
    obs = pd.DataFrame({"disease": pd.Categorical(conditions)}, index=ids.astype(str))
    return Slice(ids, obs)


class TestConditionLabels(unittest.TestCase):
    def setUp(self):
        self.slices = [
            make_slice(10, ["WT", "WT"]),
            make_slice(20, ["Diabetes", "Diabetes"]),
            make_slice(30, ["WT", "WT"]),
        ]
        self.matches = [np.array([1, 0]), np.array([0, 1])]

    def test_replicates_share_one_global_encoding(self):
        _, _, y, _ = get_the_feature(self.slices, self.matches, label_key="disease")
        self.assertEqual(y.dtype, np.dtype("int64"))
        assert_array_equal(y, [1, 1, 0, 0, 1, 1])

    def test_labels_follow_query_cells_and_coordinates_follow_reference(self):
        self.slices[1] = make_slice(20, ["Diabetes", "WT"])
        self.slices[2] = make_slice(30, ["Absent", "WT", "Diabetes", "Absent"])
        # 1-D matches keep query order. Paired matches select and repeat rows.
        matches = [np.array([1, 1]), np.array([[2, 1, 2], [0, 1, 1]])]
        x, xy, y, genes = get_the_feature(self.slices, matches, label_key="disease")
        self.assertEqual(genes, ["gene"])
        assert_array_equal(x[:, 0], [10, 11, 20, 21, 32, 31, 32])
        assert_array_equal(xy[:, 0], [10, 11, 11, 11, 10, 11, 11])
        assert_array_equal(y, [1, 1, 0, 1, 0, 1, 0])

    def test_default_keeps_slice_ids_without_metadata(self):
        for adata in self.slices:
            del adata.obs["disease"]
        _, _, y, _ = get_the_feature(self.slices, self.matches)
        assert_array_equal(y, [0, 0, 1, 1, 2, 2])

    def test_missing_column_raises(self):
        del self.slices[1].obs["disease"]
        with self.assertRaises(KeyError):
            get_the_feature(self.slices, self.matches, label_key="disease")

    def test_missing_condition_raises(self):
        self.slices[1] = make_slice(20, ["Diabetes", None])
        with self.assertRaises(ValueError):
            get_the_feature(self.slices, self.matches, label_key="disease")


if __name__ == "__main__":
    unittest.main()
