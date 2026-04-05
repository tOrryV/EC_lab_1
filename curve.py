import secrets
from field import PrimeField
from points import AffinePoint, ProjectivePoint


class WeierstrassCurveFp:
    def __init__(self, p, a, b, Gx, Gy, n, h, name="P-192"):
        self.F = PrimeField(p)
        self.p = self.F.p

        self.a = self.F.norm(a)
        self.b = self.F.norm(b)

        self.n = int(n)
        self.h = int(h)
        self.name = name

        self.G_affine = AffinePoint(self.F.norm(Gx), self.F.norm(Gy))
        self.G = self.affine_to_projective(self.G_affine)

    def affine_to_projective(self, P):
        if P.is_infinity():
            return ProjectivePoint.infinity()
        return ProjectivePoint(self.F.norm(P.x), self.F.norm(P.y), 1)

    def projective_to_affine(self, P):
        if P.is_infinity():
            return AffinePoint.infinity()
        z_inv = self.F.inv(P.Z)
        x = self.F.mul(P.X, z_inv)
        y = self.F.mul(P.Y, z_inv)
        return AffinePoint(x, y)

    def is_on_curve_affine(self, P):
        if P.is_infinity():
            return True
        x = self.F.norm(P.x)
        y = self.F.norm(P.y)
        left = self.F.sqr(y)
        right = (pow(x, 3, self.p) + self.F.mul(self.a, x) + self.b) % self.p
        return left == right

    def point_double(self, P):
        if P.is_infinity():
            return ProjectivePoint.infinity()

        X = self.F.norm(P.X)
        Y = self.F.norm(P.Y)
        Z = self.F.norm(P.Z)

        if Y == 0:
            return ProjectivePoint.infinity()

        Z2 = self.F.sqr(Z)
        X2 = self.F.sqr(X)
        W = (self.F.mul(self.a, Z2) + self.F.mul(3, X2)) % self.p

        S = self.F.mul(Y, Z)
        B = self.F.mul(self.F.mul(X, Y), S)

        W2 = self.F.sqr(W)
        H = (W2 - self.F.mul(8, B)) % self.p

        Xp = self.F.mul(self.F.mul(2, H), S)

        fourB_minus_H = (self.F.mul(4, B) - H) % self.p
        term1 = self.F.mul(W, fourB_minus_H)
        Y2 = self.F.sqr(Y)
        S2 = self.F.sqr(S)
        term2 = self.F.mul(8, self.F.mul(Y2, S2))
        Yp = (term1 - term2) % self.p

        S3 = self.F.mul(S, self.F.mul(S, S))
        Zp = self.F.mul(8, S3)

        return ProjectivePoint(Xp, Yp, Zp)

    def point_add(self, P1, P2):
        if P1.is_infinity():
            return P2
        if P2.is_infinity():
            return P1

        X1 = self.F.norm(P1.X)
        Y1 = self.F.norm(P1.Y)
        Z1 = self.F.norm(P1.Z)

        X2 = self.F.norm(P2.X)
        Y2 = self.F.norm(P2.Y)
        Z2 = self.F.norm(P2.Z)

        U1 = self.F.mul(Y2, Z1)
        U2 = self.F.mul(Y1, Z2)
        V1 = self.F.mul(X2, Z1)
        V2 = self.F.mul(X1, Z2)

        if V1 == V2:
            if U1 != U2:
                return ProjectivePoint.infinity()
            return self.point_double(P1)

        U = (U1 - U2) % self.p
        V = (V1 - V2) % self.p
        W = self.F.mul(Z1, Z2)

        U_sq = self.F.sqr(U)
        U2W = self.F.mul(U_sq, W)
        V_sq = self.F.sqr(V)
        V3 = self.F.mul(V_sq, V)
        two_Vsq_V2 = self.F.mul(2, self.F.mul(V_sq, V2))

        A = (U2W - V3 - two_Vsq_V2) % self.p

        X3 = self.F.mul(V, A)

        Vsq_V2 = self.F.mul(V_sq, V2)
        inner = (Vsq_V2 - A) % self.p
        termU = self.F.mul(U, inner)
        termV = self.F.mul(V3, U2)
        Y3 = (termU - termV) % self.p

        Z3 = self.F.mul(V3, W)

        return ProjectivePoint(X3, Y3, Z3)

    def _bits_lsb_first(self, k):
        if k < 0:
            raise ValueError("k must be non-negative")
        if k == 0:
            return [0]
        bits = []
        while k > 0:
            bits.append(k & 1)
            k >>= 1
        return bits

    def _bits_msb_first(self, k):
        if k < 0:
            raise ValueError("k must be non-negative")
        if k == 0:
            return [0]
        return [int(b) for b in bin(k)[2:]]

    def scalar_mul_double_and_add(self, k, P):
        if k == 0 or P.is_infinity():
            return ProjectivePoint.infinity()

        bits = self._bits_lsb_first(k)
        result = ProjectivePoint.infinity()
        temp = P

        for bit in bits:
            if bit == 1:
                result = self.point_add(result, temp)
            temp = self.point_double(temp)

        return result

    def scalar_mul_montgomery_ladder(self, k, P):
        if k == 0 or P.is_infinity():
            return ProjectivePoint.infinity()

        bits = self._bits_msb_first(k)
        R0 = ProjectivePoint.infinity()
        R1 = P

        for bit in bits:
            if bit == 0:
                R1 = self.point_add(R0, R1)
                R0 = self.point_double(R0)
            else:
                R0 = self.point_add(R0, R1)
                R1 = self.point_double(R1)

        return R0

    def random_scalar(self):
        return secrets.randbelow(self.n - 1) + 1

    def random_subgroup_point(self):
        k = self.random_scalar()
        return self.scalar_mul_montgomery_ladder(k, self.G)


def make_p192_curve():
    p = int("fffffffffffffffffffffffffffffffeffffffffffffffff", 16)
    a = int("fffffffffffffffffffffffffffffffefffffffffffffffc", 16)
    b = int("64210519e59c80e70fa7e9ab72243049feb8deecc146b9b1", 16)
    Gx = int("188da80eb03090f67cbf20eb43a18800f4ff0afd82ff1012", 16)
    Gy = int("07192b95ffc8da78631011ed6b24cdd573f977a11e794811", 16)
    n = int("ffffffffffffffffffffffff99def836146bc9b1b4d22831", 16)
    h = 1
    return WeierstrassCurveFp(p, a, b, Gx, Gy, n, h, name="P-192")
