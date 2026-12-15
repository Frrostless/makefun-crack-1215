"""Fastest Python factorer for integers below 2**62.

Pipeline per test case (up to 128 numbers):
  1. Strip factors of two by trailing-zero count.
  2. Trial division by primes below 1000, batched into primorial
     chunks whose product fits in 62 bits: one C-level gcd per chunk
     tells whether any prime in the chunk divides the number, so
     numbers with no small factor skip almost all trial work.
  3. Deterministic Miller-Rabin with tiered proven base sets
     (3 bases below 7.6e10, 4 below 2.2e13, Sinclair's 7 below 2**64).
  4. Composite cores get extended chunked trial division to 10000,
     then perfect-square / perfect-cube checks (isqrt / float root
     verified exactly), so prime powers never reach rho.
  5. Remaining composite cores are factored with Pollard's rho using
     Brent's cycle search and a gcd every 128 steps.  Several cores
     are walked at once modulo their product (CRT batching): one
     Python loop step advances every core in the batch, a single
     gcd reveals whichever core split, and solved cores are removed
     from the modulus while the walk continues for the rest.
All randomness is fixed (polynomial x*x+1, start 2, deterministic
restarts), so repeated runs write identical bytes.
"""
import os
from math import gcd, isqrt


def is_prime(n):
    """Deterministic for n < 2**64.  Caller guarantees n is odd and
    has no prime factor below 1000 (or n itself is such a prime)."""
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 75792980677:
        bases = (2, 379215, 457083754)
    elif n < 21652684502221:
        bases = (2, 1215, 34862, 574237825)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def build_chunks(limit, start=3):
    """Primes below `limit` grouped into chunks with product < 2**62.
    Returns list of (product, primes_tuple), ascending."""
    sieve = bytearray(b"\x01") * (limit // 2)
    sieve[0] = 0
    i = 3
    while i * i < limit:
        if sieve[i // 2]:
            step = i
            s0 = i * i // 2
            sieve[s0::step] = b"\x00" * ((len(sieve) - 1 - s0) // step + 1)
        i += 2
    chunks = []
    prod = 1
    group = []
    # 2 is handled by trailing zeros; start from 3.
    for p in range(start, limit, 2):
        if not sieve[p // 2]:
            continue
        if prod * p >= 1 << 62:
            chunks.append((prod, tuple(group)))
            prod = p
            group = [p]
        else:
            prod *= p
            group.append(p)
    if group:
        chunks.append((prod, tuple(group)))
    return chunks


def trial(core, chunks, factors):
    """Divide out prime factors from `chunks`.  Appends found factors
    to `factors`.  Returns (core, core_is_prime): core_is_prime is
    True when trial reached sqrt(core), proving the remainder prime."""
    for prod, primes in chunks:
        p0 = primes[0]
        if p0 * p0 > core:
            return core, True
        if gcd(core, prod) > 1:
            for p in primes:
                if p * p > core:
                    return core, True
                if core % p == 0:
                    core //= p
                    factors.append(p)
                    while core % p == 0:
                        core //= p
                        factors.append(p)
                    if core == 1:
                        return 1, False
    return core, False


def rho_single(n, c=1, y=2):
    """Pollard-Brent for one odd composite n; returns a proper factor."""
    while True:
        g = 1
        r = 1
        q = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 2
        y = 2 + c


def rho_batch(cores):
    """Factor several odd composites in one Brent walk modulo their
    product.  `cores` are distinct.  Returns {n: proper factor}."""
    result = {}
    cores = list(cores)
    mod = 1
    for n in cores:
        mod *= n
    c = 1
    y = 2
    r = 1
    q = 1
    while cores:
        x = y
        for _ in range(r):
            y = (y * y + c) % mod
        k = 0
        while k < r and cores:
            ys = y
            lim = r - k
            if lim > 128:
                lim = 128
            for _ in range(lim):
                y = (y * y + c) % mod
                q = q * (x - y) % mod
            g_all = gcd(q, mod)
            k += 128
            if g_all > 1:
                solved = []
                for n in cores:
                    gn = gcd(g_all, n)
                    if 1 < gn < n:
                        solved.append((n, gn))
                    elif gn == n:
                        # Both factors surfaced in the same chunk (or
                        # the walk cycled): replay this chunk modulo
                        # n alone to isolate a proper factor.
                        yy = ys % n
                        xx = x % n
                        gg = 1
                        steps = 0
                        while gg == 1 and steps <= lim:
                            yy = (yy * yy + c) % n
                            gg = gcd(xx - yy, n)
                            steps += 1
                        if 1 < gg < n:
                            solved.append((n, gg))
                        else:
                            solved.append((n, rho_single(n, c + 2, 3)))
                for n, gn in solved:
                    result[n] = gn
                    cores.remove(n)
                if cores:
                    mod = 1
                    for n in cores:
                        mod *= n
                    x %= mod
                    y %= mod
                    q = 1
        r *= 2
        if r > 1 << 22 and cores:
            # Extremely unlucky walk; restart with a new polynomial.
            c += 2
            y = 2 + c
            r = 1
            q = 1
    return result


def solve(xs):
    """Return list of sorted prime-factor lists, one per x in xs."""
    owners = {}          # x -> factor list being built
    order = []
    for x in xs:
        if x not in owners:
            owners[x] = []
            order.append(x)
    pool = []            # (core, exponent, factor_list) awaiting rho

    def classify(n, exp, factors, known_composite=False):
        """Route n: prime -> append, perfect power -> recurse on root,
        otherwise queue for rho."""
        while n > 1:
            if not known_composite and is_prime(n):
                factors.extend([n] * exp)
                return
            known_composite = False
            root = isqrt(n)
            if root * root == n:
                n = root
                exp *= 2
                continue
            root = round(n ** (1.0 / 3.0))
            while (root + 1) ** 3 <= n:
                root += 1
            while root ** 3 > n:
                root -= 1
            if root ** 3 == n:
                n = root
                exp *= 3
                continue
            pool.append((n, exp, factors))
            return

    chunks_small = build_chunks(1000)
    chunks_ext = build_chunks(10000, 1001) if len(order) >= 16 else None

    pending = []         # composite cores for extended trial / rho
    for x in order:
        factors = owners[x]
        core = x
        tz = (core & -core).bit_length() - 1
        if tz:
            factors.extend([2] * tz)
            core >>= tz
        if core == 1:
            continue
        core, prime = trial(core, chunks_small, factors)
        if core == 1:
            continue
        if prime or is_prime(core):
            factors.append(core)
            continue
        pending.append((core, factors))

    if pending and chunks_ext is None and len(pending) >= 8:
        chunks_ext = build_chunks(10000, 1001)
    for core, factors in pending:
        if chunks_ext:
            core, prime = trial(core, chunks_ext, factors)
            if core == 1:
                continue
            if prime:
                factors.append(core)
                continue
            # Remainder may have become prime after extraction.
            if is_prime(core):
                factors.append(core)
                continue
        classify(core, 1, factors, known_composite=True)

    while pool:
        pool.sort(key=lambda item: -item[0])
        group = []
        bits = 0
        seen = set()
        rest = []
        for item in pool:
            n = item[0]
            if len(group) < 6 and bits + n.bit_length() <= 400:
                group.append(item)
                bits += n.bit_length()
                seen.add(n)
            else:
                rest.append(item)
        pool = rest
        unique = list(seen)
        if len(unique) == 1:
            found = {unique[0]: rho_single(unique[0])}
        else:
            found = rho_batch(unique)
        for n, exp, factors in group:
            g = found[n]
            classify(g, exp, factors)
            classify(n // g, exp, factors)

    out = []
    for x in xs:
        factors = owners[x]
        factors.sort()
        out.append(factors)
    return out


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join("/input", name), "rb") as fh:
            data = fh.read()
    else:
        import sys
        data = sys.stdin.buffer.read()
        name = "stdin.in"
    nums = list(map(int, data.split()))
    xs = nums[1:1 + nums[0]] if nums else []
    lines = [" ".join(map(str, factors)) for factors in solve(xs)]
    text = "\n".join(lines) + ("\n" if lines else "")
    if names:
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        out_path = os.path.join("/output", out_name)
        fd = os.open(out_path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
        with os.fdopen(fd, "w") as fh:
            fh.write(text)
    else:
        import sys
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
