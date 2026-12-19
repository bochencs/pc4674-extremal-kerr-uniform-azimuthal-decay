"""Exact algebra checks for the radial proof, using only the Python standard library.

The analytic continuation, estimates and Cauchy problem are proved in the
accompanying text. This program checks identities, not those analytic arguments.
"""
from fractions import Fraction as F
from functools import reduce


class Poly:
    """Rational Laurent polynomials with a formal square root of minus one."""
    def __init__(self, terms):
        self.d = {k: F(v) for k, v in terms.items() if v}

    @staticmethod
    def make(x):
        if isinstance(x, Poly):
            return x
        if isinstance(x, str):
            return Poly({((x, 1),): 1})
        return Poly({(): x})

    def __add__(self, b):
        d = self.d.copy()
        for k, v in self.make(b).d.items():
            d[k] = d.get(k, 0) + v
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.d.items()})

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        d = {}
        for l, a in self.d.items():
            for r, v in self.make(b).d.items():
                powers = dict(l)
                for key, exponent in r:
                    powers[key] = powers.get(key, 0)+exponent
                n, powers['I'] = divmod(powers.get('I', 0), 2)
                k = tuple(sorted((i, j) for i, j in powers.items() if j))
                d[k] = d.get(k, 0)+a*v*(-1 if n % 2 else 1)
        return Poly(d)

    __rmul__ = __mul__

    def __pow__(self, e):
        if e < 0:
            (k, v), = self.d.items()
            if 'I' in dict(k):
                raise ValueError("negative power of imaginary monomial")
            return Poly({tuple((a, b*e) for a, b in k): v**e})
        return reduce(lambda x, _: x*self, range(e), self.make(1))

    def deriv(self, name):
        out = {}
        for k, a in self.d.items():
            if name in dict(k):
                m = dict(k)
                v = a*m[name]
                m[name] -= 1
                out[tuple(sorted((i, j) for i, j in m.items() if j))] = v
        return Poly(out)

    def conj(self):
        return Poly({k: (-v if 'I' in dict(k) else v) for k, v in self.d.items()})

    def imag(self):
        return (self.conj()-self)*I*F(1, 2)

    def real(self):
        return (self.conj()+self)*F(1, 2)


def symbols(names):
    return map(Poly.make, names.split())


def check(name, lhs, rhs):
    residual = Poly.make(lhs)-rhs
    if residual.d:
        raise ArithmeticError((name, residual.d))
    print("ok", name)


I = Poly.make('I')
check("complex ring", I**2, -1)
x, w, m, c, d, b, a, eta, u, v = symbols("x w m c d b a eta u v")
P = x + 2 + 2*x**-1
k = 2*w - m
S = w*x + 2*w + k*x**-1
check("separation", S, ((x+1)**2+1)*w*x**-1-m*x**-1)
check("radial speed", S.deriv('w'), P)
h = 2*x**-1 + 2*x**-2
p = x**-2
check("time coefficient", -P**2 + x**2*h**2, -(x+2)**2)
check("mixed time-angle coefficient", 2*(1-P*x**-1+x**2*h*p), 0)
check("angular singular term", -x**-2+x**2*p**2, 0)
check("regular first time derivative", (x**2*h).deriv('x'), 2)
check("regular first angle derivative", (x**2*p).deriv('x'), 0)
check("turning interval derivative", (x*S.deriv('x'))**2, (S-2*w)**2-4*w*k)

# Substitute x=y² to test radial conjugation without fractional powers.
y, U, V, D, C = symbols("y U V D C")
def ds(f):
    return F(1, 2)*y*f.deriv('y') + V*f.deriv('U') + D*f.deriv('V')
check("logarithmic conjugation", y**-1*ds(y**2*ds(y**-1*U)), D-F(1, 4)*U)
for sign in (-1, 1):
    z = Poly.make('z')
    phase = sign + 2*w*z**-1
    E = z**2*(I*phase.deriv('z')-phase**2) + (
        sign*z+2*w+sign*w*k*z**-1)**2-C+F(1, 4)
    check("outgoing amplitude "+str(sign), E,
          2*w*k-C+F(1, 4)-2*I*w+4*sign*w**2*k*z**-1+(w*k)**2*z**-2)

# In the square of S substitute z²=w(2w-m) before taking the imaginary part.
omega, root = a + I*eta, u + I*v
Q = (4-b)*omega**2 + 8*omega*root*c + 4*omega*(2*omega-m)*c**2-d+2*m*omega
n = a**2 + eta**2
check("rotated identity", (omega.conj()*Q).imag(),
      ((4-b)*n+8*n*c**2+d)*eta+8*n*c*v)
check("vertical strip sign",
      ((P*omega-m*x**-1)**2-d-b*omega**2+2*m*omega).imag(),
      2*eta*(a*(P**2-b)-m*(P*x**-1-1)))
A, B, T, H, q = symbols("A B T H q")
f, g = A+I*B, T+I*H
check("flux differentiation",
      (omega.conj()*(g.conj()*g-f.conj()*Q*f)).imag(),
      -eta*(T**2+H**2)-(omega.conj()*Q).imag()*(A**2+B**2))
r2 = A**2+B**2
check("unit-current amplitude numerator",
      r2*((g.conj()*g).real()+q*r2)-(f.conj()*g).real()**2,
      q*r2**2+(f.conj()*g).imag()**2)
check("horizon phase derivative in radius",
      -k*x**-2-2*w*x**-1+w*h-m*x**-2, 0)
check("radiation phase derivative in radius",
      w+2*w*x**-1-w*(1+h)-m*x**-2, -(2*w+m)*x**-2)
if not (240-62 > 3 and 11+2-20 < -1 and 640 >= 270
        and min(F(1, 200)*F(1, 4), 1-F(100, 200)) >= F(1, 1000)):
    raise ArithmeticError("loss budget")
print("ok summation and rate budget")

