# The numbers of genera of even and of odd lattices of signature
# (n_plus, n_minus) and determinant (-1)^n_minus d, for
# genus_symbol_counts_signature_sage.txt and
# genus_symbol_counts_signature_odd_sage.txt (TestGlueIsometry.g):
#   sage make_signature_genus_counts.sage
# genera(..., even=False) returns all the genera, the odd ones are the
# difference.
from sage.quadratic_forms.genera.genus import genera
SIGNATURES = [(1,1,60),(2,1,60),(1,2,60),(3,1,40),(2,2,40),(1,3,40),(4,1,24),
              (3,2,24),(5,1,16),(3,3,16),(0,2,40),(0,3,30),(9,1,8)]
even_lines = []
odd_lines = []
for (p, m, dmax) in SIGNATURES:
    for d in range(1, dmax + 1):
        n_even = len(genera((p, m), (-1)**m * d, even=True))
        n_all = len(genera((p, m), (-1)**m * d, even=False))
        even_lines.append("%d %d %d %d" % (p, m, d, n_even))
        odd_lines.append("%d %d %d %d" % (p, m, d, n_all - n_even))
for fn, lines in [("genus_symbol_counts_signature_sage.txt", even_lines),
                  ("genus_symbol_counts_signature_odd_sage.txt", odd_lines)]:
    with open(fn, "w") as f:
        f.write("\n".join(lines) + "\n")
