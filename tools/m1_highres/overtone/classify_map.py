"""Classify modes stored by mode_struct.py (npz): chi, gv, radial nodes of amplitude a / phase b on the equator, angular nodes of drho."""
import sys, numpy as np
def nodes(v, thr):
    v = v[np.abs(v) > thr * np.abs(v).max()]
    return int(np.sum(np.diff(np.sign(v)) != 0))
def classify(fn, gvmax=1e-2):
    d = np.load(fn); r, th = d['r'], d['th']; ths = np.unique(th)
    s = np.abs(th - ths[-1]) < 1e-9; o = np.argsort(r[s]); rows = []
    for i in np.argsort(d['chi'].real):
        c, g = d['chi'][i], d['gv'][i]
        if g > gvmax or c.real < 0: continue
        nn = []
        for v in (d['a'][i], d['b'][i]):
            w = v[s][o]; w = (w * np.exp(-1j*np.angle(w[np.argmax(abs(w))]))).real; nn.append(nodes(w, .005))
        v = d['drho'][i]; v = (v*np.exp(-1j*np.angle(v[np.argmax(abs(v))]))).real
        rp = r[np.argmax(abs(v))]; rr = np.unique(r); r0 = rr[np.argmin(abs(rr-rp))]
        s2 = np.abs(r-r0) < 1e-12; o2 = np.argsort(th[s2])
        rows.append((c, g, nn[0], nn[1], nodes(v[s2][o2], .05), rp))
    return rows
if __name__ == '__main__':
    for fn in sys.argv[1:]:
        print(fn)
        for c, g, na, nb, ang, rp in classify(fn):
            print('   %.6f%+.6fi gv %.1e na %d nb %d ang %d rpk %.2f' % (c.real, c.imag, g, na, nb, ang, rp))
