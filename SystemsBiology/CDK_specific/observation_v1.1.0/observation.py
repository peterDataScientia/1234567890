"""Candidate observation mappings; not calibrated to Armand data."""
import numpy as np
from scipy.special import expit

def nonnegative(x):
    x = np.asarray(x, dtype=float)
    if not np.all(np.isfinite(x)) or np.any(x < 0):
        raise ValueError("Expected finite nonnegative values")
    return x

def reporter(activity, baseline, amplitude, half_saturation):
    a = nonnegative(activity)
    b,s,k = nonnegative([baseline,amplitude,half_saturation])
    if k <= 0:
        raise ValueError("Half saturation must be positive")
    return b+s*a/(k+a)

def rb_positive_fraction(single_cell_phosphorylation, threshold, width):
    """Requires cell-level states, not bulk ppRb."""
    p = nonnegative(single_cell_phosphorylation)
    if p.ndim != 2 or p.shape[1] == 0:
        raise ValueError("Expected time by cell matrix")
    t,w = nonnegative([threshold,width])
    if w <= 0:
        raise ValueError("Width must be positive")
    return 100*expit((p-t)/w).mean(axis=1)

def e2f_transcript_rhs(mrna, active_e2f, basal, maximum, half_saturation, decay):
    m,a,b,v,k,d = nonnegative([mrna,active_e2f,basal,maximum,half_saturation,decay])
    if k <= 0:
        raise ValueError("Half saturation must be positive")
    return b+v*a/(k+a)-d*m

def s_phase_fraction(states):
    """Columns G1, S, G2M, quiescent; denominator must match experimental cohort."""
    x = nonnegative(states)
    if x.ndim != 2 or x.shape[1] != 4 or np.any(x.sum(axis=1)<=0):
        raise ValueError("Expected nonempty time by four-state population")
    return 100*x[:,1]/x.sum(axis=1)

def cell_count(relative_population, initial_count):
    n = nonnegative(initial_count)
    if n.ndim != 0 or n <= 0:
        raise ValueError("Positive scalar initial count required")
    return n*nonnegative(relative_population)

def transition_time(time, progress, threshold=1):
    t,p = nonnegative(time),nonnegative(progress)
    if t.ndim != 1 or p.shape != t.shape or len(t)<2 or np.any(np.diff(t)<=0):
        raise ValueError("Expected aligned increasing time grid")
    hit = np.flatnonzero(p>=threshold)
    if not len(hit):
        return np.nan
    i=hit[0]
    if i==0:
        return t[0]
    return t[i-1]+(threshold-p[i-1])*(t[i]-t[i-1])/(p[i]-p[i-1])

if __name__ == "__main__":
    assert np.allclose(reporter([0,1,2],0,2,1),[0,1,4/3])
    assert np.allclose(rb_positive_fraction([[1,1]],1,.1),[50])
    assert np.allclose(s_phase_fraction([[1,2,1,0]]),[50])
    assert np.allclose(cell_count([1,2],100),[100,200])
    assert transition_time([0,2],[0,2])==1
    assert np.isnan(transition_time([0,2],[0,.5]))
    assert e2f_transcript_rhs(1,1,0,2,1,1)==0
    print("PASS: seven synthetic assertions; no biological calibration")
