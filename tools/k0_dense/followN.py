"""followL.py for families that turn in omega (any matter): extrapolates chi in the star number instead of omega.
The first csv column then holds the star number of profiles/bs2d_NNNNN.dat; omega is read from the background file when the tables are assembled.
Stars that are still being computed are waited for (WAIT = seconds without a new star before giving up, default 0: stop at the first missing one)."""
import gc, os, re, sys, time
import followL
F = followL.follow
F.omega_of = lambda bg: float(re.search(r'(\d+)\.dat$', bg).group(1))
_load, WAIT = F.load, float(os.environ.get('WAIT', '0'))


def load(bg, G, k, matrices=True):
    gc.collect()          # the truncated problem of the previous star sits in a reference cycle and doubles the memory
    t = time.time()
    while not os.path.exists(bg) or time.time() - os.path.getmtime(bg) < 2:    # the solver may still be writing it
        if not os.path.exists(bg) and time.time() - t > WAIT:
            sys.exit('no star ' + bg)
        time.sleep(1)
    return _load(bg, G, k, matrices)


F.load = load
if __name__ == '__main__':
    F.main()
