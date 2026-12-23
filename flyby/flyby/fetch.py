"""Stream the public Fermi-LAT weekly archive, keeping a compact >1 GeV photon table and 30 s pointing history.

Each raw photon file (~100 MB) is deleted once reduced. Re-running resumes. Usage: python fetch.py OUTDIR [workers]
"""
import os, re, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from astropy.io import fits

BASE = 'https://heasarc.gsfc.nasa.gov/FTP/fermi/data/lat/weekly/'
EMIN, ZMAX = 1000., 100.   # MeV, deg

def curl(url, dst=None):
    cmd = ['curl', '-sS', '--fail', '--retry', '5', '--retry-all-errors', '-m', '900', url]
    if dst: return subprocess.run(cmd + ['-o', dst], check=True)
    return subprocess.run(cmd, check=True, capture_output=True, text=True).stdout

def bits(col):                      # FITS 32X -> uint32, bit 0 is the last element
    return np.packbits(col, axis=1).view('>u4')[:, 0].astype('u4')

def photons(path):
    with fits.open(path, memmap=False) as h:
        d = h['EVENTS'].data
        m = (d['ENERGY'] > EMIN) & (d['ZENITH_ANGLE'] < ZMAX)
        d = d[m]
        gti = np.c_[h['GTI'].data['START'], h['GTI'].data['STOP']]
        cls, typ = bits(d['EVENT_CLASS']), bits(d['EVENT_TYPE'])
        ok = (cls & 128) > 0        # P8R3 SOURCE
        psf = np.select([(typ & b) > 0 for b in (4, 8, 16, 32)], [0, 1, 2, 3], 9)
        return dict(t=d['TIME'][ok].astype('f8'), e=d['ENERGY'][ok].astype('f4'), ra=d['RA'][ok].astype('f4'),
                    dec=d['DEC'][ok].astype('f4'), psf=psf[ok].astype('u1'), clean=((cls[ok] & 1024) > 0),
                    zen=d['ZENITH_ANGLE'][ok].astype('f4'), gti=gti)

def spacecraft(path):
    with fits.open(path, memmap=False) as h:
        d = h['SC_DATA'].data
        m = (d['DATA_QUAL'] > 0) & (d['LAT_CONFIG'] == 1) & (d['LIVETIME'] > 0)
        return {k: d[c][m].astype('f8' if k == 't' else 'f4') for k, c in dict(
            t='START', live='LIVETIME', ra='RA_SCZ', dec='DEC_SCZ', rz='RA_ZENITH', dz='DEC_ZENITH').items()}

def job(a):
    kind, name, out = a
    wk = re.search(r'_w(\d+)', name)[1]
    dst = f'{out}/{"phot" if kind == "photon" else "sc"}/w{wk}.npz'
    if os.path.exists(dst): return wk, 0
    raw = f'{out}/raw/{name}'
    try:
        curl(BASE + kind + '/' + name, raw)
        r = (photons if kind == 'photon' else spacecraft)(raw)
        np.savez(dst + '.tmp.npz', **r); os.replace(dst + '.tmp.npz', dst)
        return wk, len(r['t'])
    except Exception as e:
        return wk, f'FAILED {kind} {e}'
    finally:
        if os.path.exists(raw): os.remove(raw)

if __name__ == '__main__':
    out, nw = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 3
    sel = sys.argv[3] if len(sys.argv) > 3 else ''
    for x in ('raw', 'phot', 'sc'): os.makedirs(f'{out}/{x}', exist_ok=True)
    jobs = [(k, n, out) for k in ('spacecraft', 'photon')
            for n in sorted(set(re.findall(r'href="(lat_\w+_weekly_w\d+\w*\.fits)"', curl(BASE + k + '/')))) if sel in n]
    print(len(jobs), 'files', flush=True)
    with ProcessPoolExecutor(nw) as ex:
        for i, (w, n) in enumerate(ex.map(job, jobs)):
            if i % 25 == 0 or isinstance(n, str): print(i, w, n, flush=True)
