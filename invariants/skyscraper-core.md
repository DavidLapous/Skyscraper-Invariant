---
id: skyscraper-core
scope: CMakeLists.txt hnf_at_origin.cpp include/dynamic_matrix_adapter.hpp include/hnf_at.hpp include/skyscraper_core.hpp include/uni_b1.hpp src/skyscraper_core.cpp src/uni_b1.cpp src/hnf_at.cpp tests/core_test.cpp
status: active
fuzz_commands:
  - cmake -S . -B build-core -DSKYSCRAPER_BUILD_CLI=OFF -DSKYSCRAPER_BUILD_TESTS=ON -DPERSISTENCE_ALGEBRA_DIR=../Persistence-Algebra && cmake --build build-core && ctest --test-dir build-core --output-on-failure
---

# Invariants

## Rectangle support area

Finite rectangle has strict positive width and height. Normalized support area equals alternating sum of clipped upper-orthant areas from free-resolution degree blocks, divided by rectangle area. Invalid data throws.

## F2 search

Search reconstructs the complete F2 Grassmannian for every current induced/quotient rank, including ambient space. Induced rank above caller cap throws before any enumeration; original summand rank alone does not. Ranks zero and one never enumerate. Whole module's computed slope initializes search, so only proper nonzero subspaces are scored after it. Computed slopes compare exactly as doubles, larger first; only exactly equal slopes select the largest-rank candidate, which is the maximal sum because exhaustive enumeration contains that sum. The grid path owns its enumerated cache and never revalidates it. Entry points taking a caller cache validate it once per call through the needed rank, keep a valid cache as given, and replace a truncated, duplicated, or non-canonical one by a fresh enumeration.

## Result identity

`fixed_grid_invariant` treats input presentations as indecomposable summands of one module. Presentations are grid-backed `R2Mat`; corners and support areas read physical degrees through the shared grid embedding. It emits one CSR record per caller grade, including empty grades. Local HN factors are globally slope-sorted with deterministic ties while retaining group IDs. Packed arrays retain slopes, ranks, groups, staircase pieces, and corners. Metadata records grids, measure bounds, maximum induced rank, rank cap, complete mode, algorithm, field, coordinate order, and backend revision. Its slope tie tolerance is zero because slopes compare exactly. No dynamic option is exposed.

## Landscape and serialization

`filtered_landscape` evaluates packed staircase data on regular positive grids and returns contiguous level-major, y-major, x-minor values. Levels are nonincreasing; nonfinite derived geometry is rejected. `HNF1` serialization preserves packed factors, groups, empty pieces, bounds, and either coordinate orientation; a counted footer rejects truncated files and writer/reader share a 64 MiB `source_offsets` cap. This internal format was not released before the counted footer. Legacy `HNF` writes historical `G,row,column` records, reads both historical and interim column-row records, roundtrips exactly representable regular-grid geometry, loses factor grouping, and rejects empty pieces. Coordinate tolerance never spans one quarter of a grid step, preventing convention ambiguity. POSIX writes bind trusted parent, private temporary directory, and exclusive no-follow output through retained file descriptors, then use `renameat` to atomically replace the destination after complete output; non-sticky shared parents are rejected.

## Oracle

Legacy fixed-grid CLI path remains correctness oracle. Dynamic path remains legacy CLI-only and is not exposed by reusable core.

Evidence: `tests/core_test.cpp`.

Release tests cover clipped/negative areas, complete F2 counts through rank three, same-sized truncated-cache replacement, equal-slope maximal tied sum, exact nearby versus equal slopes, rank caps and rank-zero/one shortcuts before cache use, duplicated/truncated/invalid caller caches against a cold-cache oracle, actual rank-three HN decomposition, rank-two factor pieces, empty grades, rank-one direct sums, packed offsets, induced-rank caps, filtered landscapes, both legacy grid-index conventions, bounded HNF1 allocation, destination replacement and cleanup, and both sky formats.
