"""Testing facility for conkit.misc.__init__"""

__author__ = "Felix Simkovic"
__date__ = "10 Jan 2018"

import unittest

from conkit.misc import *
from sklearn.svm import SVC
from sklearn.preprocessing import StandardScaler


class TestMiscInit(unittest.TestCase):
    def test_load_validation_model_1(self):
        classifier, scaler = load_validation_model()
        self.assertIsInstance(classifier, SVC)
        self.assertIsInstance(scaler, StandardScaler)

    def test_load_validation_model_2(self):
        classifier, scaler = load_validation_model()
        self.assertEqual(classifier.n_features_in_, len(SELECTED_VALIDATION_FEATURES))
        self.assertEqual(scaler.n_features_in_, len(SELECTED_VALIDATION_FEATURES))

    def test_load_validation_model_3(self):
        classifier, scaler = load_validation_model()
        self.assertTrue(hasattr(classifier, 'predict_proba'))
        self.assertTrue(hasattr(scaler, 'transform'))

    def test_load_all_bundled_models_predict(self):
        # Every bundled model file must load and predict with the installed numpy and
        # scikit-learn. Guards the minimum versions in pyproject.toml: the files were saved
        # with NumPy 2 and fail to load with NumPy 1.x.
        import numpy as np
        loaded = {name: load_specific_validation_model(name)
                  for name in ('RNA_AF3_dist_', 'RNA_AF3_struct_', 'RNA_DNATCO_AF3_dist_', 'RNA_DNATCO_AF3_struct_')}
        loaded['protein'] = load_validation_model()
        for filter_type in ('CMO', 'RF'):
            loaded[filter_type + '_filter'] = load_filter(filter_type)
        for name, (model, scaler) in loaded.items():
            with self.subTest(model=name):
                features = scaler.transform(np.zeros((3, scaler.n_features_in_)))
                self.assertEqual(3, len(model.predict(features)))

    def test_normalize_1(self):
        self.assertListEqual([0.0, 0.5, 1.0], normalize([1, 2, 3]))

    def test_normalize_2(self):
        self.assertListEqual([0.0, 0.5, 1.0], normalize([0.0, 0.5, 1.0]))

    def test_normalize_3(self):
        self.assertListEqual([0.0, 0.5, 1.0], normalize([-3, -2, -1]))

    def test_normalize_4(self):
        self.assertListEqual([0.0, 1.0], normalize([1, 2]))

    def test_normalize_5(self):
        self.assertListEqual([-1.0, 1.0], normalize([1, 2], vmin=-1))

    def test_normalize_6(self):
        self.assertListEqual([0.0, 2.0], normalize([1, 2], vmax=2))

    def test_normalize_7(self):
        self.assertListEqual([0.0, -1.0], normalize([1, 2], vmax=-1))

    def test_normalize_8(self):
        self.assertListEqual([0.2, 0.8], normalize([1, 2], vmin=0.2, vmax=0.8))

    def test_normalize_9(self):
        self.assertListEqual([0.2, 0.5, 0.8], normalize([1, 2, 3], vmin=0.2, vmax=0.8))

    def test_normalize_10(self):
        self.assertListEqual([1.0, 1.0, 1.0], normalize([2, 2, 2]))

    def test_normalize_11(self):
        self.assertListEqual([0.8, 0.8, 0.8], normalize([2, 2, 2], vmin=0.2, vmax=0.8))

    def test_deprecated_1(self):
        @deprecate("0.0.0")
        def f():
            return True

        self.assertTrue(f())

    def test_deprecated_2(self):
        @deprecate("0.0.0", msg="hello world")
        def f():
            return True

        self.assertTrue(f())

    def test_deprecated_3(self):
        @deprecate("0.0.0")
        def f(a, b):
            return a + b

        self.assertEqual(2, f(1, 1))

    def test_deprecated_4(self):
        @deprecate("0.0.0")
        class Obj(object):
            pass

        self.assertTrue(Obj())

    def test_deprecated_5(self):
        class Obj(object):
            @deprecate("0.0.0")
            def f(self, a, b):
                return a + b

        self.assertEqual(2, Obj().f(1, 1))

    def test_deprecated_6(self):
        class Obj(object):
            @staticmethod
            @deprecate("0.0.0")
            def f(a, b):
                return a + b

        self.assertEqual(2, Obj.f(1, 1))

    def test_deprecated_7(self):
        class Obj(object):
            @classmethod
            @deprecate("0.0.0")
            def f(cls, a, b):
                return a + b

        self.assertEqual(2, Obj().f(1, 1))

    def test_deprecated_8(self):
        class Obj(object):
            @property
            @deprecate("0.0.0")
            def x(self):
                return 1

        self.assertEqual(1, Obj().x)

    def test_deprecated_9(self):
        class Obj(object):
            @property
            def x(self):
                return self._x

            @x.setter
            @deprecate("0.0.0")
            def x(self, x):
                self._x = x

        o = Obj()
        o.x = 2
        self.assertEqual(2, o.x)

    def test_deprecated_10(self):
        class Obj(object):
            @staticmethod
            @deprecate("0.0.0")
            def f(a, b):
                return a + b

        with self.assertWarns(DeprecationWarning):
            result = Obj.f(1, 1)
        self.assertEqual(2, result)

    def test_deprecated_11(self):
        class Obj(object):
            CONST = 5

            @classmethod
            @deprecate("0.0.0")
            def f(cls, a, b):
                return a + b + cls.CONST

        with self.assertWarns(DeprecationWarning):
            result = Obj.f(1, 1)
        self.assertEqual(7, result)

    def test_dnatco_categories_is_list(self):
        self.assertIsInstance(DNATCO_CATEGORIES, list)

    def test_dnatco_categories_length(self):
        # 14 CANA classes + DNATCO_TOT_RMSD
        self.assertEqual(15, len(DNATCO_CATEGORIES))

    def test_dnatco_categories_contents(self):
        expected = ['AAA', 'AAw', 'AAu', 'A-B', 'B-A', 'BBB', 'BBw', 'B12', 'BB2', 'miB', 'ICL', 'OPN', 'SYN', 'ZZZ', 'DNATCO_TOT_RMSD']
        self.assertListEqual(expected, DNATCO_CATEGORIES)


if __name__ == "__main__":
    unittest.main(verbosity=2)
