"""Efficiency in the unscrambled sky: run the frozen discover.py / finalize.py on the real sky plus injected flybys.
inject_real.py discover|finalize ARGS...   Only change: load_sky never scrambles. Frozen files are not modified."""
import os, sys, runpy
C = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'flyby'); sys.path.insert(0, C)
import tracks
_ls = tracks.load_sky
def load_sky(path=None, seed=0, scramble=True, hook=None): print('unscrambled sky + injections', flush=True); return _ls(path, seed, False, hook)
tracks.load_sky = load_sky
mod = sys.argv[1]; assert sys.argv[2] == 'flyby'
sys.argv = [os.path.join(C, mod + '.py')] + sys.argv[2:]
runpy.run_path(sys.argv[0], run_name='__main__')
