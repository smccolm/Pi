"""Check the elliptic pullback and seed simplification as exact rational identities."""
from sympy import Rational, cancel, diff, symbols


def check():
    m = symbols("m")
    y = 4*m*(1-m)
    h = 1-4*y
    z = -27*y/h**3
    dz = diff(z,m)
    # Clausen's square has parameters (1/12,5/12;1). Under this pullback
    # its square root is h^(1/4) * 2F1(1/2,1/2;1;m). Verify the second-order
    # ODE coefficients. Both analytic solutions equal 1 at the origin.
    log_h = diff(h,m)/(4*h)
    B = cancel((1-Rational(3,2)*z)*dz/(z*(1-z)) - diff(dz,m)/dz)
    C = cancel(-Rational(5,144)*dz**2/(z*(1-z)))
    assert cancel(2*log_h+B-(1-2*m)/(m*(1-m))) == 0
    assert cancel(diff(log_h,m)+log_h**2+B*log_h+C+1/(4*m*(1-m))) == 0

    L,v = symbols("L v")
    U = (L+1)/(L-1)*((3*L-1)/(3*L+1))**3
    J = -64*L**2/((L**2-1)*(9*L**2-1)**3)
    assert cancel(J+(U-1)**2/(4*U)) == 0
    x = (v-1)**2/(4*(v**2+v+1))
    assert cancel(27*x-(v**3-1)**2/(4*v**3)*(1-4*x)**3) == 0

    X,s,t = symbols("X s t")
    H = 1-4*X
    k2 = (1-s)/2
    alpha = ((1+8*X)*s*(1-t)/3-4*X+(1+4*X)*k2)/(2*H)
    assert cancel(12*H*alpha - (H*(3-s)-2*(1+8*X)*s*t)) == 0
    print("Elliptic pullback ODE, modular cubic and weighted seed identities verified.")


if __name__ == "__main__":
    check()
