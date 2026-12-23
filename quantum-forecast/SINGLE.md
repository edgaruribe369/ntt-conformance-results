## A complementary tolerance for one upward error

For a fixed feasible capacity run the full policy, obtaining stocks $I_i$ and assignments $x_i$ for targets $R_i$. Consider increasing exactly one target by a nonnegative integer $m$, keeping all others fixed. Define

$$W_n=0,\qquad W_{i-1}=\min(B-I_{i-1},x_i+W_i).$$

The largest cost-free increase at slot $i$ is unbounded if $I_i+W_i=B$ or $x_i+W_i\ge u_i$. Otherwise it is

$$m_i=I_i+W_i-R_i.$$

All single-slot margins take $O(n)$ work after the full replay. A common tolerance against one unknown error is their minimum. A box of simultaneous errors can have a smaller tolerance.

**Proof.** Raising a target only increases inventory and spill weakly. Conservation implies that the total independent volume is unchanged precisely if the final stock and every spill stay unchanged. Let $W_i$ denote how much extra stock after slot $i$ can be absorbed by the original future targets without extra spill or a final surplus. Clearly $W_n=0$. Starting slot $i$ with excess $e$ uses up to $x_i$ of it by reducing the baseline independent assignment. For no increase in spill the remaining excess $[e-x_i]_+$ must fit the post-slot stock. With baseline spill, $x_i=0$ and $I_i=B$, so this condition forces $e=0$. Thus earlier excess is harmless precisely when $[e-x_i]_+\le W_i$ and $e\le B-I_{i-1}$, proving the recurrence.

An increase in target $i$ with no earlier change adds at most $u_i-x_i$ to that assignment and can only fill the current store to $B$. Baseline spill already implies a full store and no extra assignment. In all other cases the excess after slot $i$ equals $\min(u_i-x_i,B-I_i,[R_i+m-I_i]_+)$. Compare this expression with $W_i$ to obtain the claim.

The accompanying guard_single.py checks 37,282 perturbed targets on 1,000 seeded input sequences using direct forward assignment enumeration from test_secondary.py.

### Why two individually harmless increases can cost more

Take a store of two units, no receipts, three successive demands of one and eligibility limits $(1,1,0)$. The full targets are $(1,1,0)$ and the assignments are $(0,1,0)$. Raising just the first target to two changes the assignments to $(1,0,0)$ at the same cost. Raising just the second target to two has no effect because all its eligibility is already used. Any still higher single target remains harmless. Raising both to two makes the assignments $(1,1,0)$, doubling the independent volume. Thus even unbounded individual tolerances can accompany a zero common box tolerance.

### Field comparisons

Using the same modeled inputs as the main study, limit perturbations to strictly positive targets. With T12 held earlier and 1% eligibility, a single upward error of up to 3.889150710 normalized rate-seconds anywhere in the selected set leaves total independent volume unchanged. Simultaneous errors bounded by 1.520 do the same. At 10% the corresponding limits are 51.297423980 and 23.061448160. These are conditional calculations on normalized railway rates, with modeled demand and fixed capacities. The allowance measures target precision. The calculation assumes perfect knowledge of the input timeline.

Run the following from the directory containing the planner and checks. The field script uses the same input files and the main guards.json. For each of 24 profiles it checks a limiting slot by direct replay at the exact threshold and one count above.

~~~sh
python3 -B guard_single.py
python3 -B single_field.py inputs | cmp - single_field.json
~~~
