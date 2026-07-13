#!/usr/bin/env python3
"""Claim registry: frozen statement -> certificate module -> proof status.

Single source of truth for the paper's verification appendix.  The LaTeX
table paper/generated/claim_index.tex is GENERATED from this registry by
cert_suite_foundations.py — never hand-edited.

Statement numbering and status classifications are frozen in THEOREMS.md.
`status` values:
  hand            hand-proved-in-paper; certificate is corroboration
  hand+cert       hand proof except the named finite step(s), which the
                  certificate carries
  cert-essential  contains at least one load-bearing finite fact with no
                  realistic hand proof (the named finite core)
`fast` marks modules that finish in well under 10 s (the CI push subset).
`adversarial` lists independent twin implementations in certs/adversarial/.
`lemma` names the in-text certificate lemma(s) whose statement the module
verifies, where one exists (the ten advertised certificate lemmas
2.5, 2.6, 3.6-3.8, 4.6, 7.5-7.8); printed in the claim index so the
lemma <-> module correspondence is explicit.
"""
from __future__ import annotations

CLAIMS = [
    dict(claim="Prop. 2.1", slug="fano-heawood",
         title="Fano/Heawood combinatorics",
         module="cert_gauge_fano_heawood", status="hand", fast=True,
         adversarial=()),
    dict(claim="Prop. 2.2", slug="group",
         title="|G|=168, simple, G = PSL(2,7), classes and degrees",
         module="cert_gauge_group_psl27", status="hand+cert (explicit iso)",
         lemma="Lem. 2.5", fast=True, adversarial=("independent_gauge_klein_fresh",)),
    dict(claim="Prop. 2.3", slug="steinberg-triplet",
         title="Steinberg character; V_C = End_0(U); det U trivial",
         module="cert_gauge_steinberg_triplet", status="hand", fast=True,
         adversarial=()),
    dict(claim="Prop. 2.4", slug="klein-quartic",
         title="Klein quartic; Chevalley-Weil Hodge triplet",
         module="cert_gauge_klein_quartic", status="hand+cert (bookkeeping)",
         lemma="Lem. 2.6", fast=False, adversarial=("independent_gauge_klein_fresh",)),
    dict(claim="Def. 3.1", slug="transporter-category",
         title="Fixed-sector transporter category (shared builder)",
         module=None, status="definition (core/category.py)", fast=True,
         adversarial=()),
    dict(claim="Prop. 3.2", slug="dimensions",
         title="Cochain dimensions; rational ranks and cohomology",
         module="cert_gauge_dimensions", status="cert-essential (the ranks)",
         lemma="Lem. 3.6", fast=True, adversarial=("independent_gauge_galois_colour",)),
    dict(claim="Thm. 3.3", slug="galois-component",
         title="Splitting: C7 isolated; B Gal(F8/F2); St^Sigma = Z[zeta3]",
         module="cert_gauge_galois_component", status="hand", fast=True,
         adversarial=("independent_gauge_galois_colour", "independent_gauge_galois_fresh")),
    dict(claim="Thm. 3.4", slug="integral-cohomology",
         title="H^1 = Z^4 + Z/3; H^2 = 0; H^3 = Z/3; colour is Galois",
         module="cert_gauge_integral_cohomology",
         status="cert-essential (Lem. 3.7(i)-(v): integral Smith data of "
                "the H^1 relation matrix and of d^2; 7-object "
                "torsion-freeness; mod-2 ranks of d^0, d^1; localising "
                "gauge)",
         lemma="Lem. 3.7", fast=False,
         adversarial=("independent_gauge_galois_colour", "independent_gauge_galois_fresh")),
    dict(claim="Prop. 3.5", slug="duality",
         title="Duality involution of Pi; signs relative to the declared "
               "oriented-chain transport (both conventions computed)",
         module="cert_gauge_duality",
         status="hand+cert (integral H^1 matrices, both transports)",
         lemma="Lem. 3.8", fast=True, adversarial=()),
    dict(claim="Prop. 4.1", slug="point-stabiliser",
         title="G_p = S4 on the four off-lines; A_p = A4; two S4 classes",
         module="cert_weak_point_stabiliser", status="hand", fast=True,
         adversarial=()),
    dict(claim="Thm. 4.2", slug="canonical-cover",
         title="SL(2,7) stem cover; preimages 2.A4 = SL2(F3), binary octahedral",
         module="cert_weak_canonical_cover", status="hand+cert (explicit isos)",
         lemma="Lem. 4.6", fast=True, adversarial=()),
    dict(claim="Thm. 4.3", slug="doublet",
         title="Unique det-trivial doublet H in SU(2); A4 has none",
         module="cert_weak_doublet", status="hand", fast=True,
         adversarial=()),
    dict(claim="Thm. 4.4", slug="weak-galois",
         title="Weak centre = Galois-fixed norm-one torus of F9",
         module="cert_weak_galois_action", status="hand", fast=True,
         adversarial=("independent_weak_galois", "independent_gauge_galois_fresh")),
    dict(claim="Lem. 4.5", slug="outer-duality",
         title="Polarity-induced outer involution; S4-class fusion; "
               "character conjugation",
         module=None, status="hand (no dedicated module)", fast=True,
         adversarial=()),
    dict(claim="Lem. 5.1", slug="kernel-identity",
         title="Kernel identity; mu_nm = mu_n x mu_m (CRT)",
         module="cert_dichotomy_kernel_identity", status="hand", fast=True,
         adversarial=()),
    dict(claim="Thm. 5.2", slug="canonical-multiplet",
         title="Canonical multiplet U + H; determinants trivial; Phi(-1)",
         module="cert_dichotomy_canonical_multiplet",
         status="hand (restriction bookkeeping corroborated)", fast=True,
         adversarial=()),
    dict(claim="Lem. 5.3", slug="forcing",
         title="3a+2b=0 primitive => (2,-3); kernel mu_6",
         module="cert_dichotomy_forcing", status="hand", fast=True,
         adversarial=()),
    dict(claim="Thm. 5.4", slug="dichotomy",
         title="Dichotomy (Theorem B); S(U(3)xU(2)); theta_6 bookkeeping; "
               "u(5) ambient menu",
         module="cert_dichotomy_envelope",
         status="hand (u(5) ambient-menu stabilisers certified: both det "
                "lines -> su(3)+su(2), dim 11; det W -> su(5))",
         fast=True,
         adversarial=("independent_lattice_deck_fresh",)),
    dict(claim="Cor. 5.5", slug="arithmetic-identity",
         title="Arithmetic identity (Theorem A); Catalan pair (F8, F9)",
         module="cert_dichotomy_arithmetic_identity", status="hand", fast=True,
         adversarial=("independent_gauge_galois_fresh",)),
    dict(claim="Lem. 6.1", slug="dark-branch",
         title="Branch B structurally dark (no kinetic-mixing portal)",
         module=None, status="hand (no finite content)", fast=True,
         adversarial=()),
    dict(claim="Thm. 7.1", slug="deck-conductor",
         title="Forced deck (unique index-9 lattice) and conductor plane",
         module="cert_lattice_deck_conductor",
         status="cert-essential (72-family facts; stability enumeration)",
         lemma="Lems. 7.5, 7.6", fast=True,
         adversarial=("independent_lattice_deck_fresh",)),
    dict(claim="Prop. 7.2", slug="salem",
         title="A2^++ Coxeter/Salem identification; GCM sweep",
         module="cert_lattice_salem",
         status="cert-essential (Lem. 7.7: the other 23 orderings, the "
                "3834-GCM symmetric sweep, and the exhaustive paw/path "
                "family sweeps for the non-symmetric realisers -- the "
                "full-range 995814-GCM sweep is the twin's; the Salem "
                "facts (i) are hand)",
         lemma="Lem. 7.7", fast=True, adversarial=("independent_gauge_klein_fresh",)),
    dict(claim="Prop. 7.3", slug="nerve",
         title="Nerve H^2 = Z/3 = H^2(Gal(F8/F2); Z); 7-object component 0",
         module="cert_gauge_nerve",
         status="cert-essential (Lem. 7.8: the 7-object component's "
                "acyclicity; components and H^2(B C3) are hand)",
         lemma="Lem. 7.8", fast=True, adversarial=("independent_gauge_klein_fresh",)),
    dict(claim="Lem. 7.4", slug="reflections-preserve",
         title="Reflections s_i preserve Cartan forms (symmetric, "
               "diagonal 2; no integrality used)",
         module=None, status="hand (no finite content)", fast=True,
         adversarial=()),
]

# modules that appear in the fast CI subset (push builds)
FAST_MODULES = [c["module"] for c in CLAIMS if c["module"] and c["fast"]]
ALL_MODULES = [c["module"] for c in CLAIMS if c["module"]]

# documented old -> new migration map (legacy suite in
# the legacy verification suite); kept here as machine-readable record
MIGRATION = {
    "v1_geometry": ["cert_gauge_fano_heawood", "cert_gauge_group_psl27",
                    "cert_gauge_steinberg_triplet", "core/group.py"],
    "v2_boundary_probe": ["cert_gauge_dimensions", "core/group.py"],
    "v2b_transporter_probe": ["cert_gauge_dimensions"],
    "v2c_cohomology": ["cert_gauge_dimensions"],
    "v2d_integral_torsion": ["cert_gauge_integral_cohomology"],
    "v2e_cap_torsion": ["cert_gauge_integral_cohomology"],
    "v2f_dual_check": ["cert_gauge_integral_cohomology"],
    "v2g_higher_cohomology": ["cert_gauge_dimensions"],
    "v3_cap_algebra": ["cert_dichotomy_envelope", "cert_dichotomy_kernel_identity",
                       "cert_dichotomy_forcing", "core/capalgebra.py"],
    "v4_weak_sector": ["cert_weak_doublet", "cert_lattice_deck_conductor"],
    "v5_forced_gluing": ["cert_dichotomy_kernel_identity", "cert_dichotomy_forcing",
                         "cert_dichotomy_arithmetic_identity", "cert_weak_doublet"],
    "v6_one_object": ["cert_gauge_group_psl27", "cert_weak_point_stabiliser",
                      "cert_weak_canonical_cover", "cert_weak_doublet",
                      "cert_dichotomy_canonical_multiplet", "cert_gauge_steinberg_triplet"],
    "v7_duality": ["cert_gauge_duality"],
    "v8_deck_conductor": ["cert_lattice_deck_conductor"],
    "v9_galois": ["cert_gauge_galois_component", "cert_gauge_integral_cohomology",
                  "cert_weak_galois_action", "cert_dichotomy_arithmetic_identity"],
    "v10_klein_a2pp": ["cert_gauge_klein_quartic", "cert_lattice_salem",
                       "cert_gauge_nerve", "cert_gauge_galois_component"],
}
