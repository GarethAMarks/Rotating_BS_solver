"""scan.py with the truncated angular basis (env LMAX, as followL.py); same arguments."""
import os, runpy, sys
R = os.environ.get('RBS', '/home/user/rotating_bs_solver') + '/tools'
sys.path[:0] = [R + '/k0_dense', R + '/open_problems_1223']
import followL
sys.modules['follow'].load = followL.load
runpy.run_path(R + '/open_problems_1223/scan.py', run_name='__main__')
