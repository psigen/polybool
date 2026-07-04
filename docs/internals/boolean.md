# Boolean operations (lines)

See [`src/boolean.rs`](../../src/boolean.rs). The line-only boolean is an
arrangement-and-classification pipeline, chosen because each step is exact and
independently testable rather than relying on flag bookkeeping during the sweep.

## Pipeline

1. **Extract edges** (M5). Each operand's directed boundary edges are collected
   (owner A or B), dropping zero-length edges.
2. **Validate** (M5). Within an operand, two edges may meet only at a shared
   vertex. Any proper crossing, T-junction, or collinear overlap ⇒
   `Error::InvalidRegion`. Self-intersecting input is rejected, not repaired.
3. **Split into atomic edges** (M7). Every pairwise intersection point (and both
   endpoints of every collinear overlap) is used to cut edges into atomic pieces
   that meet only at endpoints. Coincident atomic edges are **deduplicated** —
   which is exactly how a shared edge between the two operands is resolved into a
   single boundary piece.
4. **Classify and select** (M6). For each unique atomic edge, an exact rational
   point is constructed strictly inside the arrangement face on each side (shoot
   a ray along the edge normal to the nearest edge; take the halfway point). The
   winding numbers of A and B at those two points give the region membership on
   each side; the edge is on the result boundary iff the operation's predicate
   `f(inA, inB)` differs across the two sides. Selected edges are oriented so the
   result interior lies on their left.
5. **Reconnect** (M7). The selected edges are chained into oriented contours;
   at a vertex of degree > 2 the next edge is chosen by exact clockwise angular
   order. Interior-on-left tracing yields CCW outer contours and CW holes — the
   `Region` convention — so results round-trip as inputs.

## Why exact side points

The classification never nudges by an epsilon. The ray-to-nearest-edge
construction produces a genuine rational point guaranteed to lie in one face
(the open segment from the midpoint to the first hit crosses no edge), so the
winding-number membership there is exact and unambiguous. The region predicate:

| op | `f(inA, inB)` |
|----|---------------|
| union | `inA ∨ inB` |
| intersection | `inA ∧ inB` |
| difference | `inA ∧ ¬inB` |
| xor | `inA ⊕ inB` |

## Validation

- **Membership oracle** — the primary check. For points off all boundaries,
  `member(result, p) == op(member(A, p), member(B, p))`. Run over ~1,000,000
  points across 400 random rectangle pairs and all four operations, plus concave
  shapes.
- **Exact area identity** — `|A∪B| + |A∩B| = |A| + |B|`, checked exactly (doubled
  integer areas) on random inputs.
- **Structural** — known areas and contour/hole counts for overlapping, nested,
  disjoint, identical, and edge-sharing rectangles.

## Complexity and gaps

Splitting is pairwise O(n²) and classification casts a ray against all edges;
overall well above optimal but correctness-first (performance is milestone M14,
which introduces the sweep-driven incremental labeling). The degree > 2 vertex
handling and a broader self-touch validity check are hardened in the adversarial
pass (A1).
