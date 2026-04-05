class PrimeField:
    def __init__(self, p):
        self.p = int(p)

    def norm(self, a):
        return a % self.p

    def add(self, a, b):
        return (a + b) % self.p

    def sub(self, a, b):
        return (a - b) % self.p

    def mul(self, a, b):
        return (a * b) % self.p

    def sqr(self, a):
        a %= self.p
        return (a * a) % self.p

    def inv(self, a):
        a %= self.p
        if a == 0:
            raise ZeroDivisionError("inverse of 0 does not exist")
        return pow(a, self.p - 2, self.p)
