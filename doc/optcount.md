# optcount: exact number of minimum-width vertex orderings

`src/C/optcount.c` is a separate program. For a graph G on n ≤ 64 vertices it computes pw(G) and

  A(G) = number of orderings v_1..v_n of V(G) whose vertex separation equals pw(G),

exactly, with no modular arithmetic. With `-s A-B` it does this for the square-sum graphs G_n, n = A..B, and prints `n a(n)` lines (b-file format).

## Definitions

For an ordering σ with prefixes S_i = {v_1, …, v_i}, the width is w(σ) = max_i |N(S_i) ∖ S_i|. The vertex separation vs(G) is the minimum of w over all orderings, and vs(G) = pw(G) (Kinnersley 1992). This is the convention of kpw.

The frontier DP of the Hamiltonian-path program uses the reversed convention: the frontier after i steps is {u ∈ T_i : N(u) ⊄ T_i}, where T_i is the prefix of length i. For an undirected graph, if T = V ∖ S, then T ∩ N(V∖T) = N(S) ∖ S as sets. So reversing an ordering maps one convention to the other, prefix by prefix, and A(G) is the same in both.

A(G) counts orderings, not path decompositions. Several orderings can give the same path decomposition.

## Algorithm

Call a prefix set S *k-feasible* if some ordering of S has all its prefixes with boundary ≤ k. Let count(S) be the number of such orderings of S. Then

  count(∅) = 1,  count(T) = Σ count(T ∖ {x}),

where the sum runs over x ∈ T with T ∖ {x} k-feasible and |N(T) ∖ T| ≤ k. The number of orderings of width ≤ k is count(V).

The program builds the layers |S| = 1, 2, …, n forward. It keeps only the current and the next layer, in open-addressing hash tables. Each entry holds S, the neighbourhood union N(S) (so the test for S ∪ {x} costs one OR and one popcount), and count(S).

- **Exact arithmetic.** A count is at most n!. Each count is stored as W 64-bit words, with W = ⌊log₂(n!)/64⌋ + 1 (W = 5 at n = 64). Addition carries across words, so it cannot overflow; an overflow check aborts if it ever does. There is no CRT and no floating point in the counts.
- **Finding pw.** k is increased from a start value until count(V) > 0. A layer that becomes empty ends a run early. With `-p P` the search starts at P, after first checking that k = P − 1 gives 0. So the printed pw is certified in both directions:
  - an ordering of width pw exists;
  - none of width pw − 1 does.
- **`-k K`** counts orderings of width ≤ K, with no claim that K is minimal.
- Dead-end sets (those that cannot reach V) are kept until the end. They cost memory but contribute nothing to count(V).

Memory is about (16 + 8W)/0.75 bytes per entry, at most two layers at once, plus a transient copy while a table grows. Time is proportional to (number of feasible sets) × n.

## Verification

`tests/test_optcount.py` (15 tests, all pass) checks:
- `-s 1-8` against brute force over all n! permutations (pw and count);
- 12 random graphs on ≤ 8 vertices, against brute force;
- G_26, G_30 and G_33 against the Python layer DP `census.full_dag`, an independent implementation that stores every layer and counts backwards;
- the `-k` and `-p` semantics, including the error when P exceeds pw.

In addition:
- For 25 ≤ n ≤ 40 the counts agree with `census.py` to all printed digits.
- The total number of feasible sets agrees with `fullcount.c`: 5,355,819 for n = 50 and 8,968,784 for n = 55.

## Results for G_n (n ≤ 56)

`data/optcount_sq.txt` has n, pw, a(n) and the time (Cowork VM, 1 thread); `data/b_optcount_sq.txt` has the b-file lines.

pw(G_n), n = 1..56:
0,0,1,1,1,1,1,1,1,1,1,1,2,2,2,2,2,2,3,3,3,3,3,3,4,5,5,5,5,5,5,5,5,5,5,6,6,7,7,7,8,9,9,9,9,9,9,9,9,9,9,9,9,9,10,10

a(n), n = 1..24:
1,2,6,24,40,96,96,96,192,192,384,384,564960,257952,238944,528480,738432,1879128,15055855296,23788106112,12881637504,6074647296,1168115712,291840000

On the VM (3 GB, 1 thread) every n ≤ 56 takes at most 52 s. Most of the 52 s at n = 42 is the run at k = 8 that certifies pw(G_42) = 9. G_57 (pw 11; 51.7M feasible sets, largest layer 12.8M) needs more than the VM's 3 GB. The Linux machine should take it and a few more terms. Each unit of pw multiplies the number of feasible sets several times over, so expect memory, not time, to set the limit.

## Draft OEIS entry

- **Name:** Number of orderings of the vertices of the square-sum graph on {1..n} (i ~ j iff i + j is a square) whose vertex separation equals the pathwidth of that graph.
- **Offset:** 1.
- **Comments:**
  - The vertex separation of an ordering v_1..v_n is the maximum over i of the number of vertices outside {v_1..v_i} that are adjacent to a vertex in it. Its minimum over all orderings is the pathwidth (Kinnersley).
  - Reversing an ordering gives the equivalent count with "vertices in {v_1..v_i} adjacent to a vertex outside it".
- **Program:** optcount.c (forward layer DP over feasible prefix sets, exact multi-word counts).

Before submitting:
- Search the OEIS for the first terms and for the companion sequence pw(G_n). That sequence may itself be new; it is the second column of `data/optcount_sq.txt`.
- The small cases are degenerate. For n ≤ 2, G_n has no edges, so a(n) = n!. For n = 3..12, pw(G_n) = 1.
