from curve import make_p192_curve
from ecdsa import NIST192p


def same_affine(P, x_ref, y_ref):
    if P.is_infinity():
        return False
    return P.x == x_ref and P.y == y_ref


def main():
    curve = make_p192_curve()
    G = curve.G

    print("=" * 60)
    print("REFERENCE CHECK AGAINST ECDSA LIBRARY")
    print("=" * 60)
    print("Curve:", curve.name)
    print("Reference curve: NIST192p")
    print()

    failures = 0
    tests = 20

    ref_generator = NIST192p.generator
    ref_order = NIST192p.order

    # Перевіримо, що порядок збігається
    if curve.n != ref_order:
        print("[FAILED] Curve order n does not match reference library.")
        print("Our n =", hex(curve.n))
        print("Ref n =", hex(ref_order))
        return
    else:
        print("[OK]     Curve order matches reference library")

    # Перевіримо випадкові k
    for i in range(tests):
        k = curve.random_scalar()

        # Наша реалізація
        P_our_proj = curve.scalar_mul_montgomery_ladder(k, G)
        P_our = curve.projective_to_affine(P_our_proj)

        # Reference implementation
        P_ref = k * ref_generator
        x_ref = P_ref.x()
        y_ref = P_ref.y()

        ok = same_affine(P_our, x_ref, y_ref)

        if ok:
            print(f"[OK]     kG test #{i + 1}")
        else:
            failures += 1
            print(f"[FAILED] kG test #{i + 1}")
            print("k =", hex(k))
            print("Our x =", hex(P_our.x) if not P_our.is_infinity() else "INF")
            print("Our y =", hex(P_our.y) if not P_our.is_infinity() else "INF")
            print("Ref x =", hex(x_ref))
            print("Ref y =", hex(y_ref))
            print()

    print("\n" + "=" * 60)
    print("REFERENCE TEST SUMMARY")
    print("=" * 60)
    print(f"Total tests: {tests}")
    print(f"Failures: {failures}")

    if failures == 0:
        print("Overall result: ALL REFERENCE TESTS PASSED")
    else:
        print("Overall result: SOME REFERENCE TESTS FAILED")


if __name__ == "__main__":
    main()