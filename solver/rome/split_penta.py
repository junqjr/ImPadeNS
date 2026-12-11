"""Generate penta1bc_split.f90 (penta1bc_factor, penta1bc_solve) from penta1bc.f90.

    python3 split_penta.py penta1bc.f90 penta1bc_split.f90

Generate penta1bc_factor / penta1bc_solve from penta1bc.f90.

factor: the forward elimination of penta1bc without the right-hand-side
        updates; each multiplier is stored in the matrix entry it eliminates.
solve:  the forward right-hand-side updates with the stored multipliers,
        then the backward substitution of penta1bc, unchanged.
"""
import re, sys

src = open(sys.argv[1]).read().split('\n')
start = next(i for i, L in enumerate(src) if re.match(r'\s*subroutine penta1bc\(', L))
bwd = next(i for i, L in enumerate(src) if 'B A C K W A R D' in L)
end = max(i for i, L in enumerate(src) if re.match(r'\s*end\s*$', L))
fwd_start = next(i for i, L in enumerate(src) if 'F O R W A R D' in L) - 1
head = src[start:fwd_start]          # subroutine line .. declarations
fwd = src[fwd_start:bwd - 1]
back = src[bwd - 1:end + 1]

DO = re.compile(r'^\s*do\b', re.I)
ENDDO = re.compile(r'^\s*end\s*do\b', re.I)

def blocks(lines):
    """Yield (i, j) ranges of top-level-in-context do-blocks starting at each 'do' line."""
    out = {}
    stack = []
    for i, L in enumerate(lines):
        if DO.match(L):
            stack.append(i)
        elif ENDDO.match(L):
            out[stack.pop()] = i
    return out

def drop(lines, pred):
    """Remove every do-block whose first line satisfies pred(block_lines)."""
    while True:
        b = blocks(lines)
        hit = None
        for i, j in sorted(b.items()):
            if pred(lines[i:j + 1]):
                hit = (i, j)
                break
        if not hit:
            return lines
        lines = lines[:hit[0]] + lines[hit[1] + 1:]

def body(bl):
    return [L for L in bl[1:-1] if L.strip() and not DO.match(L) and not ENDDO.match(L)]

is_rhs_upd = lambda bl: re.match(r'^\s*do iv', bl[0]) and all(re.match(r'^\s*rhs\(iv', L) for L in body(bl)) and body(bl)
is_mat_upd = lambda bl: re.match(r'^\s*do q', bl[0]) and all(re.match(r'^\s*mat\(iv', L) for L in body(bl)) and body(bl)
is_fact = lambda bl: re.match(r'^\s*do iv', bl[0]) and all(re.match(r'^\s*fact\(iv\)', L) for L in body(bl)) and body(bl)

MULT = re.compile(r'^(\s*)mult\(iv\)\s*=\s*-(mat\(iv,[^)]*\)).*$')

# ---- factor ----
f = drop(list(fwd), is_rhs_upd)
nf = []
for L in f:
    nf.append(L)
    m = MULT.match(L)
    if m:
        nf.append(f"{m.group(1)}{m.group(2)} = mult(iv)")
nmult_f = sum(1 for L in nf if MULT.match(L))

# ---- solve ----
s = drop(list(fwd), is_mat_upd)
s = drop(s, is_fact)
ns = []
for L in s:
    m = MULT.match(L)
    ns.append(f"{m.group(1)}mult(iv) = {m.group(2)}" if m else L)
nmult_s = sum(1 for L in ns if re.match(r'^\s*mult\(iv\) = mat', L))
assert nmult_f == nmult_s, (nmult_f, nmult_s)
assert not any(re.match(r'^\s*mat\(iv.*= *mat', L) for L in ns)
assert not any(re.match(r'^\s*rhs\(', L) for L in nf)

def sub(name, h, bodylines, purpose):
    h = ['\t!> @brief ' + purpose, h[0].replace('penta1bc(', name + '(')] + h[1:]
    return h + bodylines

hdr = """!> @file penta1bc_split.f90
!! @brief penta1bc split into a factorization and a solve (generated).
!!
!! GENERATED from penta1bc.f90 by split_penta.py -- do not edit by hand.
!! penta1bc_factor is the forward elimination of penta1bc without the
!! right-hand-side updates; every multiplier is stored in the matrix entry
!! it eliminates (an entry that penta1bc never reads again).
!! penta1bc_solve repeats the right-hand-side updates of the forward
!! elimination with the stored multipliers, in the same order, followed by
!! the backward substitution of penta1bc, unchanged. Factor + solve give
!! bitwise the same result as penta1bc; the factorization can then be reused
!! for further right-hand sides (implicit sub-iterations, IMPADENS_LHS_REUSE).
!! @see time_ysweep
"""
fac_ret = ['!=============================================================================!', '\treturn', '\tend']
out = [hdr]
out += sub('penta1bc_factor', head, nf + fac_ret, 'Factorization part of penta1bc (multipliers stored in place).')
out += ['', '']
out += sub('penta1bc_solve', head, ns + back, 'Solve part of penta1bc with the stored factorization.')
open(sys.argv[2], 'w').write('\n'.join(out) + '\n')
print("multipliers:", nmult_f, "factor lines", len(nf), "solve lines", len(ns) + len(back))
