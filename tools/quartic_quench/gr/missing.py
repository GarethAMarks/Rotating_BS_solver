"""missing.py : planned sectors with no rows yet, as 'STAR K GRID' lines"""
import pandas as pd,os
N={1:'q1_L1000_w0.90',2:'q2_L1000_w0.92',3:'q3_L3000_w0.90',4:'q4_L4000_w0.90',5:'q5_L10000_w0.90',6:'q6_L10000_w0.90',7:'q5_L10200_w0.90',8:'q6_L9800_w0.90'}
K={1:5,2:6,3:7,4:9,5:11,6:12,7:11,8:12}
P=[]
for s in N:
    for g in '23': P+=[(s,k,g) for k in range(K[s]+1)]
    if s<7: P+=[(s,k,'1') for k in range(K[s]+1)]
    for g in 'RS': P+=[(s,k,g) for k in (range(5) if s<5 else [2,3,0] if s<7 else [2])]
    P+=[(s,k,'G') for k in (range(5) if s<5 else [0,1,2,3,4,5,8] if s<7 else [3,4] if s==7 else [3,5])]
LOW={3:[3,4],4:[3,4,5,6],5:[2,3,4,5,6,7,8],6:[3,4,5,6,7,8,9],7:[2,3,4,5,6,7,8],8:[3,4,5,6,7,8,9]}
P+=[(s,k,'L') for s in LOW for k in LOW[s]]+[(s,k,'M') for s in LOW for k in LOW[s] if os.path.exists('cp/runM')]
for s,k,g in P:
    f='cp/%s_%s.csv'%(N[s],g); d=pd.read_csv(f) if os.path.exists(f) else pd.DataFrame(dict(k=[],parity=[]))
    if len(set(d[d.k==k].parity))<2: print(s,k,g)
