"""Exact-rational regression for the displayed finite-band coefficients.
This does not verify Coulomb estimates, IMS, or nonlinear path gluing.
"""
import random
import sympy as s

I = s.eye(2)
J0 = I.col_join(s.zeros(2))
D = s.diag(0, 0, 2, 5)
G = s.diag(0, 0, s.Rational(1, 2), s.Rational(1, 5))
Z = s.zeros(2)
for seed in range(20):
    rng = random.Random(seed)
    def symmetric():
        m = s.Matrix(4, 4, lambda i, j: rng.randint(-4,4))
        return m + m.T
    f = {p:symmetric() for p in range(2,7)}
    X, Y = (-G*f[p]*J0 for p in (2,3))
    J = {0:J0, 2:X, 3:Y}
    def product(A,B):
        out = {}
        for i,a in A.items():
            for j,b in B.items():
                if i+j<=6: out[i+j] = out.get(i+j, s.zeros(a.rows,b.cols))+a*b
        return out
    JT = {i:a.T for i,a in J.items()}
    Gram = product(JT,J)
    N = {0:I, **{i:-Gram[i]/2 for i in (4,5,6)}}
    assert product(product(N,Gram),N) == {0:I, **{i:Z for i in (2,3,4,5,6)}}
    c,a = rng.randint(-5,5),rng.randint(-5,5)
    H = {0:D+c*s.eye(4),1:a*s.eye(4),**f}
    C = product(product(N,product(product(JT,H),J)),N)
    L = {p:J0.T*f[p]*J0 for p in f}
    assert C[0]==c*I and C[1]==a*I
    assert C[2]==L[2] and C[3]==L[3]
    assert C[4]==L[4]-X.T*D*X
    assert C[5]==L[5]-X.T*D*Y-Y.T*D*X
    assert C[6]==L[6]-Y.T*D*Y+J0.T*f[4]*X+X.T*f[4]*J0+X.T*f[2]*X-(X.T*X*L[2]+L[2]*X.T*X)/2
print("20 exact rational examples passed, through order six, including nonzero scalar monopoles.")
