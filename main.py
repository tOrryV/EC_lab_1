from curve import make_p192_curve
from points import ProjectivePoint


class TestRunner:
    def __init__(self):
        self.total = 0
        self.passed = 0

    def check(self, label, condition):
        self.total += 1
        if condition:
            self.passed += 1
            print(f"[OK]     {label}")
        else:
            print(f"[FAILED] {label}")

    def summary(self):
        print("\n" + "=" * 60)
        print("TEST SUMMARY")
        print("=" * 60)
        print(f"Passed: {self.passed}/{self.total}")
        if self.passed == self.total:
            print("Overall result: ALL TESTS PASSED")
        else:
            print("Overall result: SOME TESTS FAILED")


def same_affine(P, Q):
    if P.is_infinity() and Q.is_infinity():
        return True
    if P.is_infinity() or Q.is_infinity():
        return False
    return P.x == Q.x and P.y == Q.y


def print_affine(label, P):
    print("\n" + label)
    if P.is_infinity():
        print("O (point at infinity)")
    else:
        print("x =", hex(P.x))
        print("y =", hex(P.y))


def main():
    curve = make_p192_curve()
    t = TestRunner()

    print("=" * 60)
    print("ELLIPTIC CURVE ARITHMETIC TEST PROGRAM")
    print("=" * 60)
    print("Curve:", curve.name)
    print("p =", hex(curve.p))
    print("a =", hex(curve.a))
    print("b =", hex(curve.b))
    print("n =", hex(curve.n))
    print("h =", curve.h)

    G_aff = curve.G_affine
    G = curve.G
    O = ProjectivePoint.infinity()

    # ------------------------------------------------------------
    # 1. Generator tests
    # ------------------------------------------------------------
    print_affine("Generator G:", G_aff)

    t.check("G is not point at infinity", not G_aff.is_infinity())
    t.check("G lies on the curve", curve.is_on_curve_affine(G_aff))

    # ------------------------------------------------------------
    # 2. Coordinate conversion tests
    # ------------------------------------------------------------
    G_back = curve.projective_to_affine(curve.affine_to_projective(G_aff))
    t.check("Affine -> Projective -> Affine preserves G", same_affine(G_aff, G_back))

    # ------------------------------------------------------------
    # 3. Basic scalar multiplication tests
    # ------------------------------------------------------------
    zeroG = curve.projective_to_affine(curve.scalar_mul_montgomery_ladder(0, G))
    oneG = curve.projective_to_affine(curve.scalar_mul_montgomery_ladder(1, G))
    twoG_mul = curve.projective_to_affine(curve.scalar_mul_montgomery_ladder(2, G))
    twoG_double = curve.projective_to_affine(curve.point_double(G))

    t.check("[0]G = O", zeroG.is_infinity())
    t.check("[1]G = G", same_affine(oneG, G_aff))
    t.check("[2]G = 2G", same_affine(twoG_mul, twoG_double))

    # ------------------------------------------------------------
    # 4. Neutral element tests
    # ------------------------------------------------------------
    G_plus_O = curve.projective_to_affine(curve.point_add(G, O))
    O_plus_G = curve.projective_to_affine(curve.point_add(O, G))

    t.check("G + O = G", same_affine(G_plus_O, G_aff))
    t.check("O + G = G", same_affine(O_plus_G, G_aff))

    # ------------------------------------------------------------
    # 5. Doubling consistency
    # ------------------------------------------------------------
    G_plus_G = curve.projective_to_affine(curve.point_add(G, G))
    G_double = curve.projective_to_affine(curve.point_double(G))

    t.check("G + G = 2G", same_affine(G_plus_G, G_double))

    # ------------------------------------------------------------
    # 6. Random consistency tests
    # ------------------------------------------------------------
    for i in range(10):
        k = curve.random_scalar()

        P1 = curve.projective_to_affine(curve.scalar_mul_double_and_add(k, G))
        P2 = curve.projective_to_affine(curve.scalar_mul_montgomery_ladder(k, G))

        t.check(f"Double-and-Add == Montgomery Ladder for random k #{i + 1}", same_affine(P1, P2))
        t.check(f"Random point #{i + 1} lies on curve", curve.is_on_curve_affine(P1))

    # ------------------------------------------------------------
    # 7. Group order test
    # ------------------------------------------------------------
    k = curve.random_scalar()
    P = curve.scalar_mul_montgomery_ladder(k, G)
    P_aff = curve.projective_to_affine(P)

    print_affine("Random point P = kG:", P_aff)

    t.check("Random P is not point at infinity", not P_aff.is_infinity())
    t.check("Random P lies on curve", curve.is_on_curve_affine(P_aff))

    nP = curve.scalar_mul_montgomery_ladder(curve.n, P)
    t.check("[n]P = O", nP.is_infinity())

    # ------------------------------------------------------------
    # 8. Linearity test
    # ------------------------------------------------------------
    a = curve.random_scalar()
    b = curve.random_scalar()

    left = curve.projective_to_affine(
        curve.scalar_mul_montgomery_ladder(a + b, G)
    )

    right = curve.projective_to_affine(
        curve.point_add(
            curve.scalar_mul_montgomery_ladder(a, G),
            curve.scalar_mul_montgomery_ladder(b, G)
        )
    )

    t.check("[a+b]G = [a]G + [b]G", same_affine(left, right))

    t.summary()


if __name__ == "__main__":
    main()