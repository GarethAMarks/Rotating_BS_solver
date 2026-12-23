"""fastmat.py : Problem.matrices with the outer-boundary rows set by sparse masks instead of LIL conversion (same matrices, about half the peak memory)."""
import inspect,textwrap,numpy as np,scipy.sparse as sps,rot_modes
def install():
    s=textwrap.dedent(inspect.getsource(rot_modes.Problem.matrices)); i=s.index("    outer = np.array("); j=s.index("    return A0.tocsr(), A1.tocsr(), A2.tocsr()")
    s=s[:i]+'''    N = A0.shape[0]; out = np.tile(np.arange(n) // G.Nth == G.Ns - 1, NU); D = sps.diags((~out).astype(float)).tocsr()
    A0 = D @ A0; A1 = D @ A1; A2 = D @ A2
    w = np.arange(G.Ns - 5, G.Ns); wts = fd_weights((w + 0.5) * G.ds, (G.Ns - 0.5) * G.ds, 1) / G.drds(G.s[-1]); R = G.r1[-1]
    I0, J0, V0, I1, V1 = [], [], [], [], []
    for B in range(NU):
        for j in range(G.Nth):
            row = B * n + G.ij(G.Ns - 1, j)
            if B < 10 and sommerfeld:
                for wi, wt in zip(w, wts):
                    I0.append(row); J0.append(B * n + G.ij(wi, j)); V0.append(wt)
                I0.append(row); J0.append(row); V0.append(1.0 / R); I1.append(row); V1.append(-1j)
            else:
                I0.append(row); J0.append(row); V0.append(1.0)
    A0 = A0 + sps.csr_matrix((V0, (I0, J0)), shape=(N, N)); A1 = A1 + sps.csr_matrix((V1, (I1, I1)), shape=(N, N))
'''+s[j:]
    ns=dict(rot_modes.__dict__); exec(s,ns); rot_modes.Problem.matrices=ns['matrices']
