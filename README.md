# Proof package: character table sums

These files support the paper "On a conjecture of Fields about character table sums" by Bibek Nagpal ([paper.pdf](paper.pdf)). The proofs in the paper need no computer. These files check the numbers.

- Run `sh verify.sh`. It computes the tables in Section 6 with GAP, checks the formula in Remark 3.4 for four groups, and recomputes the order-1500 case in Python without GAP. The line `RESULT: verified` means every stated value matched.
- `gap-output.txt` and `python-output.txt` hold a recorded run.
- `search/` holds the search of 46,286 smaller groups. `out_a.txt` is the log for orders 201 to 1499 and `out_test.txt` is the log for order 1500. A `HIT` line is a non-abelian group with s <= b.
- To repeat the search: install the full SmallGroups library (smallgrp 1.5.4), set `SMALLGRP_ROOT` to the folder that contains its `pkg` folder, then run `python3 run.py o1.txt new` inside `search/`. It took about 35 minutes on 4 cores.
- `search/subgroups_p5.g` lists the groups P:K for p = 5 described in Section 2, and compares each with the formula in Proposition 3.3. Run `gap -q subgroups_p5.g` in `search/`; the recorded result is `subgroups_p5_output.txt`.
- `search/equality/` holds the search that found the factors in Theorem 1.2. Run `python3 eq3.py 14 67` there; it needs sympy and scipy. The recorded result is `output.txt`.
- `search/equality/smaller_products.py` looks for direct products of smaller order with s = b, as stated in Section 5. Run it in `search/equality/`; it needs sympy. The recorded result is `smaller_products_output.txt`. The only product it finds is the one in the paper.
- In the search for smaller groups, `lib.g` skips a full character table when a lower bound for s already exceeds b. The bound: each non-central class C contributes at least 1 + (|C| - 1)/D constituents, where D bounds the degrees of G/Z(G).

## Priority

J. Ong published the order-1500 counterexample on 15 December 2026: https://github.com/junhong128/fields-conjecture-counterexample. The infinite family and the failure of the equality statement are the claims of this paper. Searches on 24 December 2026 found neither elsewhere.
