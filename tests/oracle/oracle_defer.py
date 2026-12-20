import sys, random
sys.path.insert(0, sys.argv[1])
import highspy
from oracle_alien import run_case
rng = random.Random(1)
nearly = 1 + 2e-12
cases = {
  "alone": (2, [([0, 1], [1.0, 1.0]), ([0, 1], [1.0, nearly])], {0, 1}),
  "shares": (5, [([0, 1], [1.0, 1.0]), ([0, 1], [1.0, nearly]), ([1, 2, 3, 4], [1.0, 1.0, 1.0, 1.0]), ([2, 3, 4], [1.0, 2.0, 3.0]), ([2, 3, 4], [1.0, -1.0, 1.0])], {0, 1, 2, 3, 4}),
  "equal columns": (4, [([0, 1], [1.0, 2.0]), ([0, 1], [1.0, 2.0]), ([2, 3], [1.0, 1.0]), ([2, 3], [1.0, -1.0])], {0, 1, 2, 3}),
  "empty": (3, [([], []), ([1], [2.0])], {0, 1, 4}),
}
for name, (m, cols, basic) in cases.items():
    start, index, value, order, solves = run_case(m, len(cols), cols, basic, rng)
    print(name, "n", len(cols), "highs basic variables:", sorted(order), "order", order)
