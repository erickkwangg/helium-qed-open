import mpmath as mp
mp.mp.dps = 25
x = mp.mpf("7.7")
g = lambda t: mp.sin(t)/t
gx = g(x)
def h(t):
    return (t*t*g(t) - x*x*gx)/(x*x - t*t)
for npan in (20, 60, 200):
    T = npan*mp.pi
    edges = sorted([mp.pi*j/2 for j in range(2*npan+1)] + [x])
    p1 = mp.quad(h, edges) + x*gx/2*mp.log((T+x)/(T-x))
    # tail: Int_T^inf t sin t/(x^2 - t^2) dt  = -Int sin t / t - x^2 Int sin t/(t (t^2 - x^2)) ...
    tail_osc = mp.quadosc(lambda t: t*mp.sin(t)/(x*x - t*t), [T, mp.inf], omega=1)
    # independent tail: -(pi/2 - Si(T)) - x^2 * Int_T^inf sin t /(t (t^2 - x^2)) dt  (absolutely convergent)
    tail2 = -(mp.pi/2 - mp.si(T)) - x*x*mp.quad(lambda t: mp.sin(t)/(t*(t*t - x*x)), mp.linspace(T, T+400*mp.pi, 801))
    print(npan, mp.nstr(p1, 15), mp.nstr(tail_osc, 15), mp.nstr(tail2, 15), "sum:", mp.nstr(p1+tail_osc, 15), mp.nstr(p1+tail2, 15))
print("closed form -pi/2 cos x =", mp.nstr(-mp.pi/2*mp.cos(x), 15))
# Si/Ci closed form of PV Int_0^T t sin t/(x^2 - t^2) dt  = -(1/2) Int_0^T sin t [1/(t - x) + 1/(t + x)] dt
def F(T):
    # Int_0^T sin t/(t+x) dt = cos x (Si(T+x) - Si(x)) - sin x (Ci(T+x) - Ci(x))
    a = mp.cos(x)*(mp.si(T+x) - mp.si(x)) - mp.sin(x)*(mp.ci(T+x) - mp.ci(x))
    # PV Int_0^T sin t/(t-x) dt = cos x (Si(T-x) + Si(x)) + sin x (Ci(T-x) - Ci(x))
    b = mp.cos(x)*(mp.si(T-x) + mp.si(x)) + mp.sin(x)*(mp.ci(T-x) - mp.ci(x))
    return -(a + b)/2
for npan in (20, 60, 200, 20000):
    print("Si/Ci form to T = %d pi:" % npan, mp.nstr(F(npan*mp.pi), 15))
