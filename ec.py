
class EllipticCurve:

    def __init__(self, a, b, p):
        """
        Curve: y^2 = x^3 + ax + b  (mod p)
        """
        self.a = a
        self.b = b
        self.p = p

        discriminant = ((4 * a**3 + 27 * b**2) % p)

        if discriminant == 0:
            raise ValueError("Singular curve!")

        # Point at infinity
        self.O = None

    def is_on_curve(self, P):
        if P is None:
            return True

        x, y = P
        return ((y*y - (x*x*x + self.a*x + self.b)) % self.p) == 0

    def inverse_mod(self, x):
        return pow(x, -1, self.p)

    def point_neg(self, P):
        if P is None:
            return None
        x, y = P
        return (x, (-y) % self.p)

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P

        x1, y1 = P
        x2, y2 = Q

        if x1 == x2 and (y1 + y2) % self.p == 0:
            return None

        if P != Q:
            m = ((y2 - y1) * self.inverse_mod(x2 - x1)) % self.p
        else:
            m = ((3 * x1 * x1 + self.a) * self.inverse_mod(2 * y1)) % self.p

        x3 = (m*m - x1 - x2) % self.p
        y3 = (m*(x1 - x3) - y1) % self.p

        return (x3, y3)

    def scalar_multiplication(self, k, P):
        result = None
        addend = P

        while k:
            if k & 1:
                result = self.add(result, addend)
            addend = self.add(addend, addend)
            k >>= 1

        return result
    


# Curve y^2 = x^3 + 2x + 3 over F_97
curve = EllipticCurve(a=2, b=3, p=97)

P = (3, 6)

print("Point on curve:", curve.is_on_curve(P))

Q = curve.add(P, P)
print("2P =", Q)

R = curve.scalar_multiplication(7, P)
print("7P =", R)