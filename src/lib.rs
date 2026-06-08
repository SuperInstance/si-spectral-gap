//! Spectral gap of the fleet graph Laplacian predicts convergence speed.
//!
//! The spectral gap λ₂ (algebraic connectivity / Fiedler value) of the graph
//! Laplacian determines how quickly a fleet reaches consensus:
//!
//! - **Large λ₂**: Fast convergence, robust connectivity
//! - **Small λ₂**: Slow convergence, fragile connectivity
//! - **λ₂ = 0**: Disconnected fleet (never converges)
//!
//! The Laplacian L = D - A where D is the degree matrix and A is the adjacency matrix.
//! Its eigenvalues: 0 = λ₁ ≤ λ₂ ≤ ... ≤ λₙ

/// Fleet adjacency matrix (dense, symmetric).
#[derive(Debug, Clone)]
pub struct FleetGraph {
    pub n: usize,
    pub adj: Vec<Vec<f64>>, // adjacency matrix
}

impl FleetGraph {
    pub fn new(n: usize) -> Self {
        Self { n, adj: vec![vec![0.0; n]; n] }
    }
    pub fn add_edge(&mut self, i: usize, j: usize, w: f64) {
        self.adj[i][j] += w;
        self.adj[j][i] += w;
    }
    pub fn degree(&self, i: usize) -> f64 {
        self.adj[i].iter().sum()
    }
    /// Graph Laplacian L = D - A
    pub fn laplacian(&self) -> Vec<Vec<f64>> {
        let mut l = vec![vec![0.0; self.n]; self.n];
        for i in 0..self.n {
            let deg = self.degree(i);
            l[i][i] = deg;
            for j in 0..self.n {
                if i != j { l[i][j] = -self.adj[i][j]; }
            }
        }
        l
    }

    /// Compute eigenvalues via Jacobi iteration (symmetric matrices only).
    /// Returns sorted eigenvalues (ascending).
    pub fn eigenvalues(&self, max_iter: usize) -> Vec<f64> {
        let mut a = self.laplacian();
        jacobi_eigenvalues(&mut a, max_iter)
    }

    /// Spectral gap λ₂ (Fiedler value).
    pub fn spectral_gap(&self, max_iter: usize) -> f64 {
        let eigs = self.eigenvalues(max_iter);
        if eigs.len() < 2 { return 0.0; }
        // Find the smallest eigenvalue > epsilon (skip the zero eigenvalue)
        let mut sorted = eigs.clone();
        sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
        // First should be ~0 (connected graph), second is λ₂
        if sorted.len() >= 2 { sorted[1].max(0.0) } else { 0.0 }
    }

    /// Mixing time ≈ 1/λ₂ (steps to reach near-uniform distribution).
    pub fn mixing_time(&self, max_iter: usize) -> f64 {
        let gap = self.spectral_gap(max_iter);
        if gap < 1e-12 { f64::INFINITY } else { 1.0 / gap }
    }

    /// Algebraic connectivity (same as spectral gap).
    pub fn algebraic_connectivity(&self, max_iter: usize) -> f64 {
        self.spectral_gap(max_iter)
    }

    /// Is the graph connected? (λ₂ > 0)
    pub fn is_connected(&self, max_iter: usize) -> bool {
        self.spectral_gap(max_iter) > 1e-10
    }

    /// Number of connected components ≈ count of eigenvalues < epsilon.
    pub fn n_components(&self, max_iter: usize) -> usize {
        let eigs = self.eigenvalues(max_iter);
        let mut sorted = eigs;
        sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
        sorted.iter().filter(|&&e| e < 1e-8).count().max(1)
    }

    /// Cheeger constant upper bound: h(G) ≤ λ₂/2
    pub fn cheeger_upper_bound(&self, max_iter: usize) -> f64 {
        self.spectral_gap(max_iter) / 2.0
    }

    /// Convergence analysis.
    pub fn convergence_analysis(&self, max_iter: usize) -> ConvergenceAnalysis {
        let gap = self.spectral_gap(max_iter);
        let mixing = self.mixing_time(max_iter);
        let connected = self.is_connected(max_iter);
        let components = self.n_components(max_iter);
        let eigs = self.eigenvalues(max_iter);
        let mut sorted = eigs;
        sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
        ConvergenceAnalysis {
            spectral_gap: gap,
            mixing_time: mixing,
            is_connected: connected,
            n_components: components,
            eigenvalues: sorted,
            cheeger_bound: gap / 2.0,
        }
    }
}

/// Convergence analysis result.
#[derive(Debug, Clone)]
pub struct ConvergenceAnalysis {
    pub spectral_gap: f64,
    pub mixing_time: f64,
    pub is_connected: bool,
    pub n_components: usize,
    pub eigenvalues: Vec<f64>,
    pub cheeger_bound: f64,
}

/// Jacobi eigenvalue algorithm for symmetric matrices.
fn jacobi_eigenvalues(a: &mut Vec<Vec<f64>>, max_iter: usize) -> Vec<f64> {
    let n = a.len();
    if n == 0 { return vec![]; }
    if n == 1 { return vec![a[0][0]]; }

    for _ in 0..max_iter {
        // Find largest off-diagonal element
        let mut max_val = 0.0;
        let (mut p, mut q) = (0, 1);
        for i in 0..n {
            for j in (i+1)..n {
                if a[i][j].abs() > max_val {
                    max_val = a[i][j].abs();
                    p = i; q = j;
                }
            }
        }
        if max_val < 1e-12 { break; }

        // Compute rotation angle
        let app = a[p][p];
        let aqq = a[q][q];
        let apq = a[p][q];
        let theta = if (app - aqq).abs() < 1e-15 { std::f64::consts::FRAC_PI_4 }
                    else { 0.5 * (2.0 * apq / (app - aqq)).atan() };
        let c = theta.cos();
        let s = theta.sin();

        // Apply Givens rotation
        for i in 0..n {
            if i != p && i != q {
                let aip = a[i][p];
                let aiq = a[i][q];
                a[i][p] = c * aip + s * aiq;
                a[p][i] = a[i][p];
                a[i][q] = -s * aip + c * aiq;
                a[q][i] = a[i][q];
            }
        }
        let new_pp = c * c * app + 2.0 * s * c * apq + s * s * aqq;
        let new_qq = s * s * app - 2.0 * s * c * apq + c * c * aqq;
        a[p][p] = new_pp;
        a[q][q] = new_qq;
        a[p][q] = 0.0;
        a[q][p] = 0.0;
    }

    (0..n).map(|i| a[i][i]).collect()
}

/// Graph topology factories.
pub fn complete_graph(n: usize) -> FleetGraph {
    let mut g = FleetGraph::new(n);
    for i in 0..n { for j in (i+1)..n { g.add_edge(i, j, 1.0); } }
    g
}

pub fn ring_graph(n: usize) -> FleetGraph {
    let mut g = FleetGraph::new(n);
    for i in 0..n { g.add_edge(i, (i + 1) % n, 1.0); }
    g
}

pub fn star_graph(n: usize) -> FleetGraph {
    let mut g = FleetGraph::new(n);
    for i in 1..n { g.add_edge(0, i, 1.0); }
    g
}

pub fn path_graph(n: usize) -> FleetGraph {
    let mut g = FleetGraph::new(n);
    for i in 0..n.saturating_sub(1) { g.add_edge(i, i + 1, 1.0); }
    g
}

pub fn disconnected_graph(n: usize) -> FleetGraph {
    FleetGraph::new(n)
}

pub fn grid_graph(rows: usize, cols: usize) -> FleetGraph {
    let n = rows * cols;
    let mut g = FleetGraph::new(n);
    for r in 0..rows {
        for c in 0..cols {
            let i = r * cols + c;
            if c + 1 < cols { g.add_edge(i, i + 1, 1.0); }
            if r + 1 < rows { g.add_edge(i, i + cols, 1.0); }
        }
    }
    g
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_complete_spectral_gap() {
        let g = complete_graph(5);
        let gap = g.spectral_gap(100);
        // Complete graph K₅: λ₂ = n/(n-1) * 1 = 5/4 = 1.25
        assert!(gap > 0.5, "Complete graph should have large spectral gap, got {}", gap);
    }

    #[test]
    fn test_ring_spectral_gap() {
        let g = ring_graph(6);
        let gap = g.spectral_gap(200);
        assert!(gap > 0.0, "Ring should be connected, got λ₂ = {}", gap);
        // Ring has smaller gap than complete
        let complete_gap = complete_graph(6).spectral_gap(200);
        assert!(gap < complete_gap, "Ring gap {} should be < complete gap {}", gap, complete_gap);
    }

    #[test]
    fn test_disconnected_zero_gap() {
        let g = disconnected_graph(5);
        let gap = g.spectral_gap(100);
        assert!(gap < 0.01, "Disconnected graph should have ~0 gap, got {}", gap);
    }

    #[test]
    fn test_connected_check() {
        assert!(complete_graph(4).is_connected(100));
        assert!(!disconnected_graph(4).is_connected(100));
        assert!(ring_graph(5).is_connected(200));
    }

    #[test]
    fn test_n_components() {
        assert_eq!(disconnected_graph(5).n_components(100), 5);
        assert_eq!(complete_graph(5).n_components(100), 1);
    }

    #[test]
    fn test_mixing_time_finite() {
        let g = complete_graph(5);
        let t = g.mixing_time(100);
        assert!(t.is_finite() && t > 0.0);
    }

    #[test]
    fn test_mixing_time_infinite_disconnected() {
        let g = disconnected_graph(5);
        let t = g.mixing_time(100);
        assert!(t.is_infinite());
    }

    #[test]
    fn test_spectral_gap_ordering() {
        // Complete > Star > Path (for same n)
        let c = complete_graph(8).spectral_gap(200);
        let s = star_graph(8).spectral_gap(200);
        let p = path_graph(8).spectral_gap(200);
        assert!(c >= s, "Complete {} should >= Star {}", c, s);
        // Star and path may vary but both should be positive
        assert!(s > 0.0);
        assert!(p > 0.0);
    }

    #[test]
    fn test_cheeger_bound() {
        let g = complete_graph(6);
        let h = g.cheeger_upper_bound(200);
        assert!(h > 0.0);
    }

    #[test]
    fn test_laplacian_rows_sum_zero() {
        let g = ring_graph(5);
        let l = g.laplacian();
        for i in 0..g.n {
            let row_sum: f64 = l[i].iter().sum();
            assert!((row_sum).abs() < 1e-10, "Row {} sum = {}", i, row_sum);
        }
    }

    #[test]
    fn test_laplacian_positive_semidefinite() {
        let g = complete_graph(4);
        let eigs = g.eigenvalues(200);
        for e in &eigs {
            assert!(*e >= -0.01, "Eigenvalue {} should be ≥ 0", e);
        }
    }

    #[test]
    fn test_grid_spectral_gap() {
        let g = grid_graph(3, 3);
        let gap = g.spectral_gap(200);
        assert!(gap > 0.0, "Grid should be connected");
    }

    #[test]
    fn test_convergence_analysis() {
        let g = complete_graph(6);
        let analysis = g.convergence_analysis(200);
        assert!(analysis.is_connected);
        assert_eq!(analysis.n_components, 1);
        assert!(analysis.spectral_gap > 0.0);
        assert!(analysis.mixing_time.is_finite());
    }

    #[test]
    fn test_weighted_graph() {
        let mut g = FleetGraph::new(3);
        g.add_edge(0, 1, 2.0);
        g.add_edge(1, 2, 1.0);
        let gap = g.spectral_gap(200);
        assert!(gap > 0.0);
    }

    #[test]
    fn test_single_node() {
        let g = FleetGraph::new(1);
        let eigs = g.eigenvalues(100);
        assert_eq!(eigs.len(), 1);
        assert!((eigs[0]).abs() < 0.01);
    }
}
