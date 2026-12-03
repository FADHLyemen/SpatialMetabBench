"""Processed benchmark bundle: spots, domains, measured MSI targets (with annotation confidence), producer gene sets,
expression of the gene-set universe, canonical baseline statistics and the MSR eigenbasis fix-up.

Bundle layout (format ``spatialmetabbench-bundle/1``)::

    bundle.json                       metadata, constants, sections, provenance
    obs.parquet                       one row per spot: block, section_id, obs_id, x_um, y_um, domain, species,
                                      reg_error_um, reg_pass, donor
    features.parquet                  one row per measured MSI feature (target): ids, annotation level A-D,
                                      high_confidence, producer / consumer gene sets, metabolite key
    targets/<block>.parquet           measured MSI intensities (TIC-normalised log1p), spots x features (wide)
    expression/<block>.npz|.genes.tsv log1p CP10k of the producer/consumer gene universe, spots x genes (CSR)
    msr/degenerate_eigvecs.npz        canonical vectors of degenerate Moran eigenspaces (see msr_section)
    msr/eigenvalues.npz               canonical Moran spectrum per section (consistency check)
    reference/                        canonical benchmark-v2.0 statistics of baselines, random sets and the 7 tools
    reference_maps/                   identifier maps used by the tool adapters
    example_predictions/              feature-level predictions of the 7 benchmarked tools (as evaluated in v2.0)
    example_raw/                      raw tool outputs for adapter tests
"""
import os, json, hashlib, functools
import numpy as np, pandas as pd, scipy.sparse as sp
from ._harness import metrics as M, common as C

FORMAT = "spatialmetabbench-bundle/1"

class Bundle:
    def __init__(self, path):
        self.path = os.path.abspath(path)
        mf = os.path.join(self.path, "bundle.json")
        if not os.path.exists(mf):
            raise FileNotFoundError(f"not a SpatialMetabBench bundle (no bundle.json): {self.path}")
        self.meta = json.load(open(mf))
        if self.meta.get("bundle_format") != FORMAT:
            raise ValueError(f"unsupported bundle format {self.meta.get('bundle_format')!r} (expected {FORMAT})")
        self.dataset_id = self.meta["dataset_id"]
        self._msr = {}

    def __repr__(self):
        return f"Bundle({self.dataset_id!r}, sections={len(self.sections)}, features={len(self.features)}, path={self.path!r})"

    # ------------------------------------------------------------------ tables
    def _p(self, *rel):
        return os.path.join(self.path, *rel)

    @functools.cached_property
    def obs(self):
        """Spot table (block, section_id, obs_id, x_um, y_um, domain, species, reg_error_um, reg_pass, donor)."""
        return pd.read_parquet(self._p("obs.parquet"))

    @functools.cached_property
    def features(self):
        """Measured MSI targets with annotation (human1/hmdb ids, confidence level A-D, high_confidence) and gene sets."""
        F = pd.read_parquet(self._p("features.parquet"))
        F["feature_id"] = F.feature_id.astype(str)
        return F

    @property
    def blocks(self):
        return list(dict.fromkeys(self.obs.block))

    @property
    def sections(self):
        return list(dict.fromkeys(self.obs.section_id))

    def section_table(self):
        """One row per section: block, n_spots, reg_pass (registration QC), donor."""
        O = self.obs
        return O.groupby("section_id", sort=False).agg(block=("block", "first"), n_spots=("obs_id", "size"),
                                                         reg_pass=("reg_pass", "first"), donor=("donor", "first"),
                                                         reg_error_um=("reg_error_um", "first")).reset_index()

    def targets(self, block):
        """Wide measured-target table of one block: section_id, obs_id, then one column per feature (float32)."""
        T = pd.read_parquet(self._p("targets", f"{block}.parquet"))
        return T

    def target_matrix(self, block):
        """(obs rows of the block in bundle order, Y n x F float32 array, feature ids) - the harness Y."""
        Ob = self.obs[self.obs.block == block].reset_index(drop=True)
        Fb = self.features[self.features.block == block].reset_index(drop=True)
        T = self.targets(block)
        assert (T.obs_id.values == Ob.obs_id.values).all(), "targets rows must follow obs order"
        return Ob, T[Fb.feature_id.tolist()].values, Fb.feature_id.values

    def expression(self, block):
        """(CSR spots x genes float32 log1p CP10k, gene Index) for the producer/consumer gene universe of the block."""
        E = sp.load_npz(self._p("expression", f"{block}.npz")).tocsr()
        genes = pd.Index(pd.read_csv(self._p("expression", f"{block}.genes.tsv"), sep="\t").gene.astype(str))
        return E, genes

    def gene_sets(self):
        """Producer / consumer gene symbols per feature (prespecified GEM / lipid-class rules of the benchmark)."""
        F = self.features
        return F[["block", "feature_id", "metabolite", "route", "producers", "consumers", "has_geneset"]].copy()

    def measured_targets(self):
        """Feature annotation with confidence levels (A/B = MS/MS or standard-confirmed, C = formula, D = putative)."""
        cols = ["block", "feature_id", "metabolite", "msi_matrix", "formula", "adduct", "mz", "level", "high_confidence",
                "human1_met_ids", "mouse1_met_ids", "hmdb_ids", "chebi_ids", "lipid_species", "lipid_classes", "subsystem"]
        return self.features[[c for c in cols if c in self.features]].copy()

    def reference(self, name):
        """Canonical benchmark-v2.0 table from reference/ (parquet or tsv), e.g. 'canonical_scores_long'."""
        for ext in (".parquet", ".tsv"):
            f = self._p("reference", name + ext)
            if os.path.exists(f):
                return pd.read_parquet(f) if ext == ".parquet" else pd.read_csv(f, sep="\t")
        raise FileNotFoundError(f"reference table {name!r} not in {self._p('reference')}")

    def reference_map(self, name):
        return pd.read_csv(self._p("reference_maps", name + ".tsv"), sep="\t", dtype=str).fillna("")

    def example_prediction(self, tool):
        """Feature-level prediction matrix of a benchmarked tool (section_id, obs_id, features...)."""
        return pd.read_parquet(self._p("example_predictions", f"{tool}.parquet"))

    def example_tools(self):
        d = self._p("example_predictions")
        return sorted(f[:-8] for f in os.listdir(d) if f.endswith(".parquet")) if os.path.isdir(d) else []

    # ------------------------------------------------------------------ MSR null
    def msr_section(self, section_id):
        """MSRSection of a section, identical to the canonical one (bm_tools, MKL threads 1).

        The Moran eigenbasis is computed locally (metrics.moran_basis). Inside degenerate eigenspaces (eigenvalue
        multiplicity > 1; at most 13 vectors per section here) any orthonormal basis is valid, and LAPACK builds return
        different ones, which changes the MSR surrogates. The canonical vectors of those eigenspaces are stored in the
        bundle and substituted here, so the surrogates (and every MSR p-value / null variance) match the canonical
        values on any BLAS/LAPACK. Outside degenerate eigenspaces eigenvectors are unique up to sign, and the MSR null
        is invariant to the sign of an eigenvector."""
        if section_id in self._msr:
            return self._msr[section_id]
        Os = self.obs[self.obs.section_id == section_id].reset_index(drop=True)
        xy = Os[["x_um", "y_um"]].values
        domains = Os.domain.values
        V, lam = M.moran_basis(xy, self.meta["constants"].get("knn_k", 6))
        ref_lam = np.load(self._p("msr", "eigenvalues.npz"))[section_id]
        if ref_lam.shape != lam.shape or np.max(np.abs(ref_lam - lam)) > 1e-8:
            raise RuntimeError(f"{section_id}: local Moran spectrum differs from the canonical one (max |d| "
                               f"{np.max(np.abs(ref_lam - lam)) if ref_lam.shape == lam.shape else 'shape'})")
        dg = np.load(self._p("msr", "degenerate_eigvecs.npz"))
        pos, vec = dg[f"{section_id}__pos"], dg[f"{section_id}__vec"]
        if len(pos):
            V = V.copy(); V[:, pos] = vec
        S = M.MSRSection.__new__(M.MSRSection)            # = MSRSection.__init__ with the canonicalised basis
        S.n = len(xy)
        S.V, S.lam = V, lam
        g = np.random.default_rng(C.stable_seed("msr", self.dataset_id, section_id))
        S.S = (g.integers(0, 2, size=(C.N_SURR, S.V.shape[1])) * 2 - 1).astype(np.float64)
        S.Dq = M.orth_design(domains)
        S.DqV = S.Dq.T @ S.V
        S.n_domains = len(np.unique(np.asarray(domains, dtype=str)))
        self._msr[section_id] = S
        return S

    # ------------------------------------------------------------------ integrity
    def verify(self):
        """Check every file against SHA256SUMS. Returns list of (relpath, status)."""
        out = []
        for line in open(self._p("SHA256SUMS")):
            h, rel = line.rstrip("\n").split("  ", 1)
            f = self._p(rel)
            if not os.path.exists(f):
                out.append((rel, "missing")); continue
            hh = hashlib.sha256(open(f, "rb").read()).hexdigest()
            out.append((rel, "ok" if hh == h else "MISMATCH"))
        return out

def load_bundle(path):
    """Open a processed bundle directory."""
    return path if isinstance(path, Bundle) else Bundle(path)
