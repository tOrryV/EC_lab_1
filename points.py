class AffinePoint:
    def __init__(self, x, y):
        self.x = x
        self.y = y

    @staticmethod
    def infinity():
        return AffinePoint(None, None)

    def is_infinity(self):
        return self.x is None and self.y is None

    def __eq__(self, other):
        return isinstance(other, AffinePoint) and self.x == other.x and self.y == other.y


class ProjectivePoint:
    def __init__(self, X, Y, Z):
        self.X = X
        self.Y = Y
        self.Z = Z

    @staticmethod
    def infinity():
        return ProjectivePoint(0, 1, 0)

    def is_infinity(self):
        return self.Z == 0

    def __eq__(self, other):
        return (
            isinstance(other, ProjectivePoint)
            and self.X == other.X
            and self.Y == other.Y
            and self.Z == other.Z
        )
