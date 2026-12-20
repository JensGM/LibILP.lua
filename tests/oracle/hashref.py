# Independent re-implementation of HiGHS's hash helpers and HighsRandom with Python integers
# (exact 64-bit arithmetic), written from HighsHash.h / HighsRandom.h, to cross-check the Lua port.
import re, sys, math
M = (1 << 64) - 1
src = open(sys.argv[1]).read()
c = [int(x, 16) for x in re.findall(r'u64\{0x([0-9a-f]{16})\}', src)]
c = c[:64]; assert len(c) == 64 and c[0] == 0xc8497d2a400d9551 and c[63] == 0x9f392fe43e2144da
M61 = (1 << 61) - 1
M31 = (1 << 31) - 1
FIB = 0x9e3779b97f4a7c15
def pair_hash(k, a, b): return ((a + c[2*k]) & M) * ((b + c[2*k+1]) & M) & M
def mulM61(a, b):
    ahi, bhi, alo, blo = a >> 32, b >> 32, a & 0xffffffff, b & 0xffffffff
    t64 = ahi * bhi & M; t32 = (ahi * blo + bhi * alo) & M; t0 = alo * blo & M
    t0 = ((t0 & M61) + (t0 >> 61)) & M
    t0 = (t0 + ((((t32 >> 29) + (t32 << 32)) & M) & M61)) & M
    ab61 = ((t64 << 3) & M) | (t0 >> 61)
    r = ((t0 & M61) + ab61) & M
    if r >= M61: r -= M61
    return r
def modexpM61(a, e):
    r = a
    while e != 1:
        r = mulM61(r, r)
        if e & 1: r = mulM61(r, a)
        e >>= 1
    return r
def mulM31(a, b):
    r = a * b; r = (r >> 31) + (r & M31)
    if r >= M31: r -= M31
    return r
def modexpM31(a, e):
    r = a
    while e != 1:
        r = mulM31(r, r)
        if e & 1: r = mulM31(r, a)
        e >>= 1
    return r
def red(h):
    h = (h >> 61) + (h & M61)
    if h >= M61: h -= M61
    return h
def sparse_combine(h, index, value=None):
    a = c[index & 63] & M61; degree = (index >> 6) + 1
    t = modexpM61(a, degree)
    if value is not None:
        value = ((value << 1) & M61) | 1
        t = mulM61(value, t)
    return red((h + t) & M)
def sparse_inverse_combine(h, index, value=None):
    a = c[index & 63] & M61; degree = (index >> 6) + 1
    t = modexpM61(a, degree)
    if value is not None:
        value = ((value << 1) & M61) | 1
        t = mulM61(value, t)
    return red((h + M61 - t) & M)
def sparse_combine32(h, index, value, inverse=False):
    value = (pair_hash(0, value & 0xffffffff, value >> 32) >> 33) | 1
    a = c[index & 63] & M31; degree = (index >> 6) + 1
    t = mulM31(value & 0xffffffff, modexpM31(a, degree))
    r = h + (M31 - t if inverse else t)
    r = (r >> 31) + (r & M31)
    if r >= M31: r -= M31
    return r
def hash_words(w):
    n = len(w)
    if n <= 2:
        b = list(w) + [0] * (2 - n)
        return pair_hash(1, b[0], b[1]) ^ (pair_hash(0, b[0], b[1]) >> 32)
    b = list(w) + [0] * (n % 2)
    P = len(b) // 2
    ph = [pair_hash(k, b[2*k], b[2*k+1]) for k in range(P)]
    A = P // 2
    return ((sum(ph[:A]) & M) ^ ((sum(ph[A:]) & M) >> 32)) * FIB & M
def vector_hash(words):
    data = b''.join(int(x).to_bytes(4, 'little') for x in words)
    pair = bytearray(8); h = 0; k = 0; ptr = 0; end = len(data)
    while ptr != end:
        numBytes = min(end - ptr, 256); numPairs = (numBytes + 7) // 8; last = numBytes - (numPairs - 1) * 8
        ch = [0, 0]
        if numPairs == 32 and h != 0:
            if h >= M61: h -= M61
            h = mulM61(h, c[k & 63] & M61); k += 1
        for N in range(numPairs, 0, -1):
            B = 8 if N > 1 else last
            pair[0:B] = data[ptr:ptr+B]; ptr += B
            p0 = int.from_bytes(pair[0:4], 'little'); p1 = int.from_bytes(pair[4:8], 'little')
            ch[N & 1] = (ch[N & 1] + pair_hash(32 - N, p0, p1)) & M
        h = (h + ((ch[0] >> 3) ^ (ch[1] >> 32))) & M
    return h * FIB & M
def double_hash_code(val):
    hashbits, exponent = math.frexp(val * 0.61803398874989484)
    hv = exponent & 0xffff
    return (hv << 16) | (int(math.ldexp(hashbits, 15)) & 0xffff)
class Rand:
    def __init__(self, seed=0):
        s = seed
        while True:
            s = pair_hash(0, s & 0xffffffff, s >> 32)
            s ^= pair_hash(1, s >> 32, seed) >> 32
            if s != 0: break
        self.s = s
    def advance(self):
        s = self.s
        s ^= s >> 12; s ^= (s << 25) & M; s ^= s >> 27
        self.s = s
    def lohi(self): return self.s & 0xffffffff, self.s >> 32
    def draw32(self, sup, nbits):
        while True:
            self.advance(); lo, hi = self.lohi()
            for n in [0,1,2,3,4,5,6,7,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31]:
                val = (pair_hash(n, lo, hi) >> (64 - nbits)) & 0xffffffff
                if val < sup: return val
    def integer(self, a=None, b=None):
        if a is None:
            self.advance(); lo, hi = self.lohi()
            return pair_hash(0, lo, hi) >> 33
        if b is not None: return a + self.integer(b - a)
        sup = a
        if sup <= 1: return 0
        nbits = (sup - 1).bit_length()
        return self.draw32(sup, nbits)
    def fraction(self):
        self.advance(); lo, hi = self.lohi()
        out = (pair_hash(0, lo, hi) >> 12) ^ (pair_hash(1, lo, hi) >> 38)
        return float(1 + out) * 2.2204460492503125e-16
    def closedFraction(self):
        self.advance(); lo, hi = self.lohi()
        out = (pair_hash(0, lo, hi) >> 11) ^ (pair_hash(1, lo, hi) >> 32)
        return float(out) * 1.1102230246251566e-16
    def real(self, a, b): return a + (b - a) * self.closedFraction()
    def bit(self):
        self.advance(); lo, hi = self.lohi()
        return pair_hash(0, lo, hi) >> 63
    def shuffle(self, data):
        for i in range(len(data), 1, -1):
            pos = self.integer(i); data[pos], data[i-1] = data[i-1], data[pos]
def p64(name, v): print("%s %08x %08x" % (name, v >> 32, v & 0xffffffff))
for k in [0, 1, 2, 57501, 91344, 159347, -1, -12345, 2147483647]: p64("hash_int %d" % k, hash_words([k & 0xffffffff]))
p64("hash_u64", hash_words([0x9abcdef0, 0x12345678]))
p64("hash_pair", hash_words([7, (-3) & 0xffffffff]))
p64("hash_tuple3", hash_words([5, 9, 77]))
for n in [1, 2, 3, 4, 5, 8, 9, 10, 15, 16]: p64("hash_words %d" % n, hash_words([(1000003 * (i + 1) + 17) & 0xffffffff for i in range(n)]))
for n in [0, 1, 2, 3, 7, 60, 63, 64, 65, 128, 129, 200, 1000]: p64("vector_hash %d" % n, vector_hash([((i * 7919) % 1009 - 300) & 0xffffffff for i in range(n)]))
h = 0
for i in [0, 5, 63, 64, 1000, 123456]: h = sparse_combine(h, i, (i * FIB + 3) & M); p64("sparse_combine %d" % i, h)
for i in [0, 5, 63, 64, 1000, 123456]: h = sparse_combine(h, i); p64("sparse_combine_nv %d" % i, h)
h = sparse_inverse_combine(h, 1000, (1000 * FIB + 3) & M); p64("sparse_inverse 1000", h)
h = sparse_inverse_combine(h, 64); p64("sparse_inverse_nv 64", h)
h32 = 0
for i in [0, 5, 63, 64, 1000, 123456]: h32 = sparse_combine32(h32, i, (i * FIB + 3) & M); print("sparse_combine32 %d %d" % (i, h32))
h32 = sparse_combine32(h32, 1000, (1000 * FIB + 3) & M, True); print("sparse_inverse32 1000 %d" % h32)
p64("mulM61", mulM61(0x1234567890abcdef & M61, 0x0fedcba987654321))
p64("modexpM61", modexpM61(0x0234567890abcdef, 1234567))
for d in [0.5, 0.5 - 1e-9, -3.25, 1e-7, 123456.789, -1e20, 1.0]: print("double_hash_code %.17g %d" % (d, double_hash_code(d)))
for seed in [0, 1, 42, 123456789]:
    r = Rand(seed)
    print("random %d integer" % seed, *[r.integer() for i in range(6)])
    print("random %d integer_sup" % seed, *[r.integer(s) for s in [1, 2, 3, 5, 10, 1000, 65536, 1000000007, 2147483647]])
    print("random %d integer_min_sup" % seed, *[r.integer(-10, 25) for i in range(4)])
    print("random %d fraction" % seed, *["%.17g" % r.fraction() for i in range(4)])
    print("random %d closedFraction" % seed, *["%.17g" % r.closedFraction() for i in range(4)])
    print("random %d real" % seed, *["%.17g" % r.real(-2.5, 7.25) for i in range(3)])
    print("random %d bit" % seed, *[r.bit() for i in range(20)])
    v = list(range(20)); r.shuffle(v); print("random %d shuffle" % seed, *v)
