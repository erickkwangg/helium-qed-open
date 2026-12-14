"""Check alpha, beta (closed-form reduced-resolvent functions) against explicit spectral components (mpmath)."""
import mpmath as mp
mp.mp.dps = 30
g = mp.euler; L2 = mp.log(2)
cA = mp.mpf(5)/2 - g - L2; cX = mp.mpf(31)/3 - 4*g
R10 = lambda r: 2*mp.exp(-r); R21 = lambda r: r*mp.exp(-r/2)/(2*mp.sqrt(6))
alpha = lambda r: (r + mp.log(r) - 1/(2*r) - cA)*R10(r)/mp.pi
beta = lambda r: (r + 4*mp.log(r) - 12/r - cX)*R21(r)/48
ip = lambda a,b: mp.quad(lambda r: a(r)*b(r)*r**2, [0,1,5,20,mp.inf])
R20 = lambda r: (1 - r/2)*mp.exp(-r/2)/mp.sqrt(2)
R30 = lambda r: 2*(1 - 2*r/3 + 2*r**2/27)*mp.exp(-r/3)/(3*mp.sqrt(3))
R31 = lambda r: 8*r*(1 - r/6)*mp.exp(-r/3)/(27*mp.sqrt(6))
R41 = lambda r: mp.sqrt(5)*r*(1 - r/4 + r**2/80)*mp.exp(-r/4)/(16*mp.sqrt(3))
print('norms', ip(R20,R20), ip(R30,R30), ip(R31,R31), ip(R41,R41))
print('<alpha|R10>', ip(alpha,R10), ' <beta|R21>', ip(beta,R21))
for n,f in ((2,R20),(3,R30)):
    exact = f(0)*R10(0)/(4*mp.pi)/(-mp.mpf(1)/2 + mp.mpf(1)/(2*n**2))
    print('alpha comp n=%d:'%n, ip(f,alpha), ' expected', exact)
for n,f in ((3,R31),(4,R41)):
    exact = ip(f, lambda r: R21(r)/(4*r**3))/(-mp.mpf(1)/8 + mp.mpf(1)/(2*n**2))
    print('beta comp n=%d:'%n, ip(f,beta), ' expected', exact)
