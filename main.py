"""PrimeCracker128: fast prime factorization of up to 128 integers below 2^62.

Strategy
--------
1. Strip powers of two with a trailing-zero count, then strip every prime
   factor up to 47 with a single gcd against their primorial (one C-level
   call instead of fifteen Python-level trial divisions).
2. Decide primality of each remaining cofactor with the deterministic
   seven-base Miller-Rabin test that is exact for every integer below 2^64,
   so strong pseudoprimes and Carmichael numbers are never misjudged.
3. Split perfect squares directly with an integer square root; this turns
   the square of a 31-bit prime (as slow for Pollard rho as a hard
   semiprime) into two primality tests.
4. Split the remaining composite cofactors with Pollard's rho using
   Brent's cycle search and batched gcds, run simultaneously for a whole
   batch of cofactors modulo their product.  By the Chinese remainder
   theorem the iteration modulo the product is exactly the iteration
   modulo each cofactor at once, so one Python-level loop advances every
   number in the batch; a gcd against the product reveals a factor of
   whichever cofactor collided first.  This shares the dominant cost --
   the rho iterations for the few hard semiprimes in a test -- across the
   batch instead of paying it once per number.

Only the standard library is used.  The program reads the single input
file in MAKEFUN_INPUT_DIR (default /input) and writes the matching
output file in MAKEFUN_OUTPUT_DIR (default /output).
"""

from math import gcd, isqrt, prod
from os import environ, listdir

# Product of the primes up to 47; fits comfortably in 62 bits.
PRIMORIAL_47 = 614889782588491410
SMALL_PRIMES = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)

# Deterministic Miller-Rabin bases for every integer below 2^64.
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

# Cofactors split together modulo their product.  Larger batches share
# more iterations but make each modular multiplication wider.
BATCH_SIZE = 6

# Steps between gcd checks inside Brent's search.
GCD_BATCH = 128


def is_prime(n):
    """Exact primality test for n below 2^64 (n odd, no factor <= 47)."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho_split(n, c=1, y=2):
    """Return a proper factor of the composite integer n (Brent's rho)."""
    return rho_resume(n, c, y, (y * y + c) % n, 1, 0)


def rho_resume(n, c, x, y, r, k):
    """Continue Brent's rho for n from a saved state.

    The state is the anchor x, the current iterate y, the stage length r
    and the position k already reached inside the comparison phase.  This
    lets the last survivor of a batch keep the iterations it has already
    paid for instead of restarting the search from scratch.
    """
    ys = y
    while True:
        while k < r:
            ys = y
            q = 1
            m = GCD_BATCH if r - k > GCD_BATCH else r - k
            # Accumulate the difference product two steps at a time and
            # reduce it only then; a modular reduction every step costs
            # more than the wider multiplication.
            for _ in range(m >> 1):
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q = q * (x - y) % n
            if m & 1:
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            if g > 1:
                if g == n:
                    # The batch captured both factors; replay it step by
                    # step to isolate one of them.
                    for _ in range(m):
                        ys = (ys * ys + c) % n
                        g = gcd(x - ys, n)
                        if g > 1:
                            break
                if g == n or g == 1:
                    # Full cycle modulo n: restart with a new polynomial.
                    return rho_split(n, c + 1, y + 1)
                return g
            k += m
        r <<= 1
        x = y
        for _ in range(r >> 2):
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
        for _ in range(r & 3):
            y = (y * y + c) % n
        k = 0


def batch_split(ns):
    """Split every composite in ns; return {n: proper factor of n}.

    Runs Brent's rho once modulo the product of the batch.  Whenever the
    batched gcd against the product is nontrivial, the cofactors it
    touches are identified individually, removed from the batch, and the
    search continues modulo the product of the rest.
    """
    result = {}
    ns = list(ns)
    if len(ns) == 1:
        n = ns[0]
        result[n] = rho_split(n)
        return result

    modulus = prod(ns)
    c = 1
    y = 2
    x = y
    ys = y
    r = 1
    q = 1
    while ns:
        x = y
        for _ in range(r >> 2):
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
        for _ in range(r & 3):
            y = (y * y + c) % modulus
        k = 0
        while k < r and ns:
            ys = y
            q = 1
            m = GCD_BATCH if r - k > GCD_BATCH else r - k
            for _ in range(m >> 1):
                y = (y * y + c) % modulus
                q *= x - y
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
            if m & 1:
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
            g = gcd(q, modulus)
            k += m
            if g == 1:
                continue
            # Identify which cofactors this batch touched.
            remaining = []
            for n in ns:
                d = gcd(q, n)
                if d == 1:
                    remaining.append(n)
                elif d < n:
                    result[n] = d
                else:
                    # q is a multiple of n: replay the batch modulo n to
                    # isolate a single factor.
                    yy = ys % n
                    xx = x % n
                    found = n
                    for _ in range(m):
                        yy = (yy * yy + c) % n
                        found = gcd(xx - yy, n)
                        if found > 1:
                            break
                    if found == n or found == 1:
                        found = rho_split(n, c + 1, 3)
                    result[n] = found
            ns = remaining
            q = 1
            if not ns:
                break
            if len(ns) == 1:
                n = ns[0]
                result[n] = rho_resume(n, c, x % n, y % n, r, k)
                ns = []
                break
            modulus = prod(ns)
            x %= modulus
            y %= modulus
            ys %= modulus
        r <<= 1
        if r > 1 << 24:
            # Extremely unlucky batch: finish the rest one by one with
            # fresh polynomials rather than looping forever.
            for n in ns:
                if n not in result:
                    result[n] = rho_split(n, c + 1, 3)
            break
    return result


def factor_all(values):
    """Return {value: sorted list of prime factors} for each distinct value."""
    factors = {v: [] for v in values}
    # Work items are (original value, cofactor still to be factored).
    work = [(v, v) for v in values]
    while work:
        hard = []
        hard_owner = {}
        for owner, n in work:
            out = factors[owner]
            # Strip powers of two.
            if n % 2 == 0:
                twos = (n & -n).bit_length() - 1
                out.extend([2] * twos)
                n >>= twos
                if n == 1:
                    continue
            # Strip prime factors up to 47 with one gcd.
            g = gcd(n, PRIMORIAL_47)
            if g > 1:
                for p in SMALL_PRIMES:
                    if g % p == 0:
                        while n % p == 0:
                            out.append(p)
                            n //= p
                if n == 1:
                    continue
            if is_prime(n):
                out.append(n)
                continue
            root = isqrt(n)
            if root * root == n:
                # Factor the root twice via a fresh round.
                work.append((owner, root))
                work.append((owner, root))
                continue
            if n not in hard_owner:
                hard.append(n)
                hard_owner[n] = [owner]
            else:
                hard_owner[n].append(owner)
        work = []
        # Split hard cofactors in batches, largest first so the hardest
        # numbers share iterations with each other.
        hard.sort(reverse=True)
        for i in range(0, len(hard), BATCH_SIZE):
            chunk = hard[i:i + BATCH_SIZE]
            splits = batch_split(chunk)
            for n in chunk:
                d = splits[n]
                for owner in hard_owner[n]:
                    work.append((owner, d))
                    work.append((owner, n // d))
    for out in factors.values():
        out.sort()
    return factors


def main():
    input_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in listdir(input_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(input_dir + "/" + name, "rb") as handle:
        data = handle.read()
    numbers = list(map(int, data.split()))
    count = numbers[0]
    values = numbers[1:1 + count]
    factors = factor_all(set(values))
    lines = [" ".join(map(str, factors[v])) for v in values]
    with open(output_dir + "/" + name[:-3] + ".out", "w") as handle:
        handle.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
