import numpy as np
import pandas as pd

import alphaquant.config.variables as aqvariables
import alphaquant.diffquant.background_distributions as aq_diff_bg
import alphaquant.diffquant.condpair_analysis as aq_condpair

FRG_MS1_CONFIG = {"ion_hierarchy": {"fragion": {"order": ["SEQ", "MOD", "CHARGE", "FRGION"]},
                                    "ms1iso": {"order": ["SEQ", "MOD", "CHARGE", "MS1ISOTOPES"]}}}


def _make_df(n_per_type, n_samples=4, seed=42):
    rng = np.random.RandomState(seed)
    names = [f"PEP{i}_{marker}_1" for marker, n in n_per_type.items() for i in range(n)]
    data = 10 + rng.randn(len(names), n_samples)
    return pd.DataFrame(data, index=names, columns=[f"S{i}" for i in range(n_samples)])


class _ConfigRestore:
    def setup_method(self):
        self._original_config = aqvariables.CONFIG_DICT

    def teardown_method(self):
        aqvariables.CONFIG_DICT = self._original_config


class TestIsSplit(_ConfigRestore):
    def test_true_when_split_pools_are_built(self):
        aqvariables.CONFIG_DICT = FRG_MS1_CONFIG
        cb = aq_diff_bg.ConditionBackgrounds(_make_df({"FRGION": 50, "MS1ISOTOPES": 50}), {}, split_by_ion_type=True)
        assert cb.is_split is True

    def test_false_in_single_pool_mode(self):
        aqvariables.CONFIG_DICT = FRG_MS1_CONFIG
        cb = aq_diff_bg.ConditionBackgrounds(_make_df({"FRGION": 50, "MS1ISOTOPES": 50}), {}, split_by_ion_type=False)
        assert cb.is_split is False

    def test_false_when_split_falls_back_to_single_pool(self):
        aqvariables.CONFIG_DICT = FRG_MS1_CONFIG
        cb = aq_diff_bg.ConditionBackgrounds(_make_df({"FRGION": 50, "MS1ISOTOPES": 3}), {}, split_by_ion_type=True)
        assert cb.is_split is False


class TestGetClusteringBackgrounds(_ConfigRestore):
    def _split_pair(self):
        aqvariables.CONFIG_DICT = FRG_MS1_CONFIG
        df1 = _make_df({"FRGION": 50, "MS1ISOTOPES": 50}, seed=1)
        df2 = _make_df({"FRGION": 50, "MS1ISOTOPES": 50}, seed=2)
        c1 = aq_diff_bg.ConditionBackgrounds(df1, {}, split_by_ion_type=True)
        c2 = aq_diff_bg.ConditionBackgrounds(df2, {}, split_by_ion_type=True)
        return df1, df2, c1, c2

    def test_split_tests_get_pooled_clustering_backgrounds_by_default(self):
        df1, df2, c1, c2 = self._split_pair()
        k1, k2, cache = aq_condpair.get_clustering_backgrounds(c1, c2, df1, df2, {}, None)
        assert k1 is not c1 and k2 is not c2
        assert k1.is_split is False and k2.is_split is False
        assert cache == {}
        assert set(k1.ion2background) == set(c1.ion2background)
        for ion, vals in c1.ion2nonNanvals.items():
            np.testing.assert_array_equal(k1.ion2nonNanvals[ion], vals)
        def shared(cb):
            frg = {id(bg) for ion, bg in cb.ion2background.items() if "_FRGION_" in ion}
            ms1 = {id(bg) for ion, bg in cb.ion2background.items() if "_MS1ISOTOPES_" in ion}
            return frg & ms1
        assert not shared(c1)
        assert shared(k1)

    def test_unsplit_backgrounds_are_reused(self):
        aqvariables.CONFIG_DICT = FRG_MS1_CONFIG
        df1 = _make_df({"FRGION": 50, "MS1ISOTOPES": 50}, seed=1)
        df2 = _make_df({"FRGION": 50, "MS1ISOTOPES": 50}, seed=2)
        c1 = aq_diff_bg.ConditionBackgrounds(df1, {}, split_by_ion_type=False)
        c2 = aq_diff_bg.ConditionBackgrounds(df2, {}, split_by_ion_type=False)
        k1, k2, cache = aq_condpair.get_clustering_backgrounds(c1, c2, df1, df2, {}, None)
        assert k1 is c1 and k2 is c2 and cache is None
