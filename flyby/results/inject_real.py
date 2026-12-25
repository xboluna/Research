"""Efficiency in the unscrambled sky: run the frozen discover.py / finalize.py on the real sky plus injected flybys.
inject_real.py discover|finalize ARGS...   Only change: load_sky never scrambles. Frozen files are not modified.
With TRUE_EXPOSURE=1 the injected flybys get the nominal LAT response (norm = 1); the search still uses its frozen norm."""
import os, sys, runpy
import numpy as np
C = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'flyby'); sys.path.insert(0, C)
import tracks
_ls = tracks.load_sky
def load_sky(path=None, seed=0, scramble=True, hook=None):
    def h(s):
        old = s.norm
        if os.environ.get('TRUE_EXPOSURE') == '1': s.norm = np.ones_like(old)
        hook(s); s.norm = old
    print('unscrambled sky + injections, true exposure:', os.environ.get('TRUE_EXPOSURE') == '1', flush=True); return _ls(path, seed, False, h if hook else None)
tracks.load_sky = load_sky
mod = sys.argv[1]; assert sys.argv[2] == 'flyby'
sys.argv = [os.path.join(C, mod + '.py')] + sys.argv[2:]
runpy.run_path(sys.argv[0], run_name='__main__')
