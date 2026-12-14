"""Re-evaluate pi*dS/dlambda at higher precision and test the PSLQ closed form found at 90 digits."""
import sys, runpy, io, contextlib
import mpmath as mp
sys.argv = ['s4_tsub_hp.py', sys.argv[1]]
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    ns = runpy.run_path('/tmp/coldrev5/s4_tsub_hp.py')
print(buf.getvalue().split('PSLQ')[0][-400:])
print('PSLQ at this precision:', buf.getvalue().split('PSLQ relation:')[1].strip())
v = ns['res'] * mp.pi
L2, L3 = mp.log(2), mp.log(3)
closed = (106174 - 18960*L2 + 186972*L3 - 73728*L2**2 + 439488*L2*L3 - 365760*L3**2 + 1161*mp.pi**2
          - 354294*mp.polylog(2, mp.mpf(1)/3)) / 2834352
print('closed form :', closed)
print('numerical   :', v)
print('difference  :', mp.nstr(v - closed, 5))
