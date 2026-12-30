"""Statistical and reproducibility checks for the existing Test 3 evaluation."""
import numpy as np
import pytest
from scipy.stats import mannwhitneyu, PermutationMethod, false_discovery_control
from scripts_benchmarking.hypothesis_test_3.production import rank_test,theta_interval,planned_bh


def test_exact_without_ties_matches_scipy_and_pairwise_superiority():
    x=np.array([1.,4.,5.]);y=np.array([0.,2.,3.,6.])
    u,p,method=rank_test(x,y)
    expected=mannwhitneyu(x,y,alternative='greater',method='exact')
    assert u==sum(a>b for a in x for b in y)
    assert p==expected.pvalue and method=='exact_Mann_Whitney_no_ties'


@pytest.mark.parametrize('x,y',[([1,1,3],[1,2,2]),([2,2],[2,2,2]),([1,3],[1,1,3,4])])
def test_ties_match_exhaustive_scipy_permutation(x,y):
    u,p,method=rank_test(x,y)
    expected=mannwhitneyu(x,y,alternative='greater',method=PermutationMethod(n_resamples=np.inf))
    assert u==expected.statistic and p==pytest.approx(expected.pvalue,abs=1e-14)
    assert 'midranks' in method


def test_bootstrap_is_reproducible_and_refuses_singleton_interval():
    x=[1,4,7];y=[0,3,9]
    assert theta_interval(x,y,123,1000)==theta_interval(x,y,123,1000)
    low,high,method=theta_interval([1],[0,2],123)
    assert np.isnan(low) and np.isnan(high) and 'singleton' in method
    low,high,method=theta_interval([3,4],[1,2],123)
    assert np.isnan(low) and np.isnan(high) and 'degenerate' in method


def test_bh_keeps_planned_family_and_does_not_invent_missing_p():
    p=np.array([.01,.04,.2,.9])
    assert np.allclose(planned_bh(p,4),false_discovery_control(p,method='bh'))
    actual=planned_bh([.01,.04,np.nan,.2,.9],5)
    assert np.isnan(actual[2])
    assert np.allclose(actual[[0,1,3,4]],[.05,.1,1/3,1.])
