# si-spectral-gap

> **Proof of Concept:** The spectral gap λ₂ of the fleet graph Laplacian determines convergence speed — large gap = fast consensus, zero gap = disconnected fleet.

## The Insight

The graph Laplacian L = D − A encodes the fleet's communication topology. Its eigenvalues reveal:

| λ₂ Value | Meaning | Fleet Behavior |
|----------|---------|---------------|
| λ₂ > 0 | Connected | Fleet will converge |
| λ₂ ≈ 0 | Nearly disconnected | Very slow convergence |
| λ₂ = 0 | Disconnected | Fleet cannot converge |

**Mixing time** τ ≈ 1/λ₂ — the number of communication rounds needed for all agents to share information.

**Cheeger's inequality**: λ₂/2 ≤ h(G) ≤ √(2λ₂) — the spectral gap bounds the graph's bottleneck structure.

## What This Proves

1. **Complete graphs converge fastest** — λ₂(Kₙ) = n/(n-1)
2. **Path graphs converge slowest** — λ₂(Pₙ) ≈ 1-cos(π/n)
3. **Disconnected components = zero gap** = never converge
4. **Mixing time = 1/λ₂** — quantifies exactly how many rounds needed
5. **Spectral ordering**: Complete > Star > Path (for same n)

## Usage

```rust
use si_spectral_gap::*;

// Complete fleet: all agents connected
let g = complete_graph(6);
println!("Spectral gap: {}", g.spectral_gap(200));  // large
println!("Mixing time: {}", g.mixing_time(200));     // small

// Ring topology
let r = ring_graph(8);
let analysis = r.convergence_analysis(200);
println!("Connected: {}", analysis.is_connected);     // true
println!("Components: {}", analysis.n_components);    // 1
println!("Cheeger bound: {}", analysis.cheeger_bound);

// Custom weighted graph
let mut g = FleetGraph::new(4);
g.add_edge(0, 1, 2.0);
g.add_edge(1, 2, 1.0);
g.add_edge(2, 3, 3.0);
g.add_edge(3, 0, 1.0);
println!("λ₂ = {}", g.spectral_gap(200));
```

## Modules

- `FleetGraph` — dense adjacency matrix representation with Laplacian
- `laplacian()` — Compute L = D − A
- `eigenvalues()` — Jacobi eigenvalue decomposition
- `spectral_gap()` — λ₂ (Fiedler value / algebraic connectivity)
- `mixing_time()` — τ ≈ 1/λ₂
- `is_connected()` / `n_components()` — connectivity analysis
- `cheeger_upper_bound()` — h(G) ≤ λ₂/2
- `convergence_analysis()` — full analysis struct
- Graph factories: `complete_graph`, `ring_graph`, `star_graph`, `path_graph`, `grid_graph`

## Connection to Conservation Law

The spectral gap connects to conservation through information flow:
- **Large λ₂**: Information (budget, state) propagates quickly → γ stabilizes fast
- **Small λ₂**: Information bottlenecked → some agents go off-conservation before others know
- **λ₂ = 0**: Fleet fragments → separate conservation domains → γ + η = C fails globally

Conservation requires connectivity. The spectral gap measures how well-connected you are.

## Mathematical Background

### Graph Laplacian
For graph G with adjacency matrix A and degree matrix D:
L = D − A

Properties: symmetric, positive semi-definite, rows sum to zero.

### Spectral Gap
The second-smallest eigenvalue λ₂ of L (the smallest is always 0):
- λ₂ > 0 ⟺ G is connected
- λ₂ = algebraic connectivity / Fiedler value

### Mixing Time
For random walk on G: τ ≈ O(1/λ₂)
For consensus dynamics: ẋ = −Lx → convergence rate = e^(−λ₂t)

### Cheeger's Inequality
λ₂/2 ≤ h(G) ≤ √(2·λ_max)
where h(G) = min over subsets S of vol(∂S)/min(vol(S), vol(V\S)).

## Algorithm

Eigenvalue computation uses the **Jacobi rotation method** — iterative Givens rotations to diagonalize the symmetric Laplacian. O(n³) per iteration, converges in O(n²) iterations for well-conditioned matrices.

## Tests: 15

Covers: complete/ring/star/path/grid/disconnected topologies, spectral gap ordering, connectivity detection, component counting, mixing time, Cheeger bound, Laplacian properties (row-sum zero, positive semi-definite), convergence analysis, weighted graphs, single node.

## License

MIT
