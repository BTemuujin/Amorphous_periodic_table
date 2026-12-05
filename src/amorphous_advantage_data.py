"""Quantitative Crystal-vs-Amorphous Advantage Benchmark Dataset.

Powers View 2 (*Crystal vs. Amorphous Advantages*) and Tab 1's *Crystal-vs-Amorphous
Callout* in the interactive Amorphous Periodic Table suite, and integrates with the
Crossref/OpenAlex DOI audit pipeline in ``src/verify_and_resolve_dois.py``.

Every benchmark entry uses exclusively Crossref-verified DOIs and canonical citations
matching ``data/verified_doi_registry.json``.
"""

from __future__ import annotations

from typing import Any, Dict, List


ADVANTAGE_DOMAINS: List[Dict[str, Any]] = [
    {
        "id": "superconductivity",
        "label": "Superconductivity Enhancement (Tc^amorphous vs. Tc^crystal)",
        "short_label": "Superconductivity",
        "accent_color": "#2563EB",
        "headline_metric": "Tc^amorphous / Tc^crystal",
        "summary": (
            "Softened low-frequency Boson-peak / transverse phonons, destruction of "
            "Peierls or semimetallic pseudogaps, and strong electron-phonon coupling "
            "lambda dramatically enhance Tc in amorphous metals and alloys."
        ),
        "physical_principles": [
            "Destruction of Peierls dimers and semimetallic crystal-field gaps boosts N(E_F)",
            "Low-frequency phonon softening increases Eliashberg spectral weight alpha^2 F(omega)",
            "Elimination of crystalline Matthias e/a dips yields smooth high-Tc plateaus",
        ],
    },
    {
        "id": "composition_freedom",
        "label": "Continuous Composition & Property Freedom (Delta x)",
        "short_label": "Composition Freedom",
        "accent_color": "#0D9488",
        "headline_metric": "Single-Phase Span Delta x",
        "summary": (
            "Absence of stoichiometric Daltonian line-compound constraints or "
            "crystalline phase boundaries allows continuous tuning of refractive index, "
            "bandgap, thermal expansion, and carrier mobility."
        ),
        "physical_principles": [
            "Non-periodic corner-sharing networks accommodate continuously varying stoichiometry",
            "Phillips-Thorpe topological constraint tuning smoothly adjusts n, Eg, and alpha",
            "Isotropic ns-orbital overlap in amorphous oxides preserves high mobility across Delta x",
        ],
    },
    {
        "id": "mechanical_corrosion",
        "label": "Elastic Strain Limit (~2%) & Grain-Boundary-Free Corrosion Resistance",
        "short_label": "Mechanics & Corrosion",
        "accent_color": "#D97706",
        "headline_metric": "Elastic Strain & Passivity",
        "summary": (
            "Lack of dislocations yields ~10x higher Hookean elastic strain (~2.0% vs. "
            "~0.2% in crystalline metals), while absence of grain boundaries and "
            "precipitates prevents localized pitting and intergranular attack."
        ),
        "physical_principles": [
            "No Peierls slip planes or mobile dislocations up to near-ideal shear strength",
            "Dense icosahedral/prismatic short-range order maximizes elastic energy storage",
            "Chemically homogeneous single-phase surfaces form uniform pinhole-free passive films",
        ],
    },
    {
        "id": "superionic_transport",
        "label": "Isotropic Superionic Solid-State Conductivity (sigma_ion)",
        "short_label": "Superionic Transport",
        "accent_color": "#16A34A",
        "headline_metric": "298 K Ionic Conductivity",
        "summary": (
            "Excess molar free volume, softened polarizable anion frameworks, and "
            "grain-boundary-free isotropic percolation boost room-temperature "
            "Li+/Na+/Ag+ diffusivity by 10^2-10^4x."
        ),
        "physical_principles": [
            "Excess free volume lowers migration saddle-point barriers between cation sites",
            "Polarizable S2- and I- sublattices flatten the electrostatic hopping potential",
            "Zero grain-boundary impedance enables isotropic 3D solid-state ion conduction",
        ],
    },
    {
        "id": "optics_dielectrics",
        "label": "Ultralow Optical Scatter, LIGO Coating Noise & High-k Dielectrics",
        "short_label": "Optics & Dielectrics",
        "accent_color": "#0284C7",
        "headline_metric": "Optical Loss & Gate Leakage",
        "summary": (
            "Macroscopic isotropy (zero birefringence, zero grain-boundary scattering "
            "or leakage paths) enables 0.20 dB/km telecom fibers, LIGO mirror coatings, "
            "and sub-nm CMOS gate oxides."
        ),
        "physical_principles": [
            "Zero birefringence and zero crystallite boundaries eliminate Mie scattering",
            "Elevated crystallization temperatures block grain-boundary gate leakage above 900 C",
            "Nanoscale free volume in disordered covalent networks enables ultralow-k interconnects",
        ],
    },
    {
        "id": "magnetism_phase_change_topology",
        "label": "Zero-Anisotropy Soft Magnetism, ns Phase-Change & Amorphous Topology",
        "short_label": "Magnetism, PCM & Topology",
        "accent_color": "#7C3AED",
        "headline_metric": "Core Loss, ns Switch & Surface TI",
        "summary": (
            "Random averaging of local magnetocrystalline anisotropy (<K1> -> 0) "
            "slashes transformer core losses by ~75%, while local coordination and "
            "topological order enable ns non-volatile memory and disorder-protected states."
        ),
        "physical_principles": [
            "Exchange length averaging suppresses effective anisotropy (<K1> -> 0) and Hc",
            "Reversible tetrahedral-octahedral local coordination flip yields 10^3x R contrast in ns",
            "Bulk disorder localizes parasitic bulk carriers while preserving spin-locked surface states",
        ],
    },
]

_DOMAIN_LABELS: Dict[str, str] = {d["id"]: d["label"] for d in ADVANTAGE_DOMAINS}


AMORPHOUS_VS_CRYSTALLINE_BENCHMARKS: List[Dict[str, Any]] = [
    # --- 1. SUPERCONDUCTIVITY ENHANCEMENT ---
    {
        "id": "bi_superconductor",
        "domain_id": "superconductivity",
        "domain_label": _DOMAIN_LABELS["superconductivity"],
        "chemical_formula": "Bi",
        "elements": ["Bi"],
        "metric_name": "Superconducting Transition Tc",
        "unit": "K",
        "amorphous_value_display": "6.1 K",
        "crystalline_value_display": "< 0.0005 K (alpha-Bi)",
        "amorphous_numeric": 6.1,
        "crystalline_numeric": 0.0005,
        "better_direction": "higher",
        "scale_type": "log10",
        "advantage_factor_label": "> 12,000x higher Tc",
        "physical_mechanism": (
            "Vapor-quenched amorphous Bi destroys the rhombohedral Peierls distortion and "
            "semimetallic pseudogap of crystalline alpha-Bi, raising N(E_F) and softening "
            "transverse phonons into the strong-coupling regime (lambda ~ 2.46)."
        ),
        "application": "Cryogenic tunnel junctions and disordered 2D superconductivity studies",
        "reference_doi": "10.1103/physrevlett.22.526",
        "source_reference": (
            'Chen et al., Phys. Rev. Lett. 22, 526 (1969) — "Phonon Spectrum of '
            'Superconducting Amorphous Bismuth and Gallium by Electron Tunneling"'
        ),
    },
    {
        "id": "ga_superconductor",
        "domain_id": "superconductivity",
        "domain_label": _DOMAIN_LABELS["superconductivity"],
        "chemical_formula": "Ga",
        "elements": ["Ga"],
        "metric_name": "Superconducting Transition Tc",
        "unit": "K",
        "amorphous_value_display": "8.4 K",
        "crystalline_value_display": "1.08 K (alpha-Ga)",
        "amorphous_numeric": 8.4,
        "crystalline_numeric": 1.08,
        "better_direction": "higher",
        "scale_type": "linear",
        "advantage_factor_label": "7.8x higher Tc",
        "physical_mechanism": (
            "Breaking the covalent Ga2 dimers of orthorhombic alpha-Ga yields a liquid-like "
            "free-electron metallic state with enhanced low-frequency Eliashberg spectral "
            "weight alpha^2 F(omega) and strong coupling (lambda ~ 2.25)."
        ),
        "application": "Strong-coupling superconducting thin-film benchmarks",
        "reference_doi": "10.1016/0370-1573(76)90040-5",
        "source_reference": (
            'Bergmann, Physics Reports 27, 159 (1976) — "Amorphous metals and their '
            'superconductivity"'
        ),
    },
    {
        "id": "moge_superconductor",
        "domain_id": "superconductivity",
        "domain_label": _DOMAIN_LABELS["superconductivity"],
        "chemical_formula": "Mo0.79Ge0.21",
        "elements": ["Mo", "Ge"],
        "metric_name": "Superconducting Transition Tc",
        "unit": "K",
        "amorphous_value_display": "7.36 K (bulk a-Mo79Ge21)",
        "crystalline_value_display": "0.92 K (BCC Mo; Ge = 0 K)",
        "amorphous_numeric": 7.36,
        "crystalline_numeric": 0.92,
        "better_direction": "higher",
        "scale_type": "linear",
        "advantage_factor_label": "8.0x higher Tc",
        "physical_mechanism": (
            "In Graybeal & Beasley's homogeneous RF-sputtered a-Mo79Ge21 bulk-limit films (Tc0 = 7.36 K "
            "vs. 0.92 K in crystalline BCC Mo, with Ge non-superconducting at 1 atm), topological disorder "
            "fills the crystalline BCC Mo N(E_F) pseudogap and softens Eliashberg alpha^2*F(omega) phonon "
            "modes while eliminating crystalline grain-boundary weak links."
        ),
        "application": "Superconducting nanowire single-photon detectors (SNSPDs) & 2D SIT devices",
        "reference_doi": "10.1103/physrevb.29.4167",
        "source_reference": "Graybeal & Beasley, Phys. Rev. B 29, 4167 (1984) — \"Localization and interaction effects in ultrathin amorphous superconducting films\"",
    },
    {
        "id": "wre_superconductor",
        "domain_id": "superconductivity",
        "domain_label": _DOMAIN_LABELS["superconductivity"],
        "chemical_formula": "W0.5Re0.5",
        "elements": ["W", "Re"],
        "metric_name": "Superconducting Transition Tc",
        "unit": "K",
        "amorphous_value_display": "7.5 K (a-W50Re50 film)",
        "crystalline_value_display": "1.70 K (HCP Re; BCC W 0.015 K)",
        "amorphous_numeric": 7.5,
        "crystalline_numeric": 1.70,
        "better_direction": "higher",
        "scale_type": "linear",
        "advantage_factor_label": "4.4x higher Tc",
        "physical_mechanism": (
            "Cryogenic vapor-quenched 5d amorphous W0.50Re0.50 (e/a = 6.5) smears out the deep "
            "crystalline BCC W d-band pseudogap minimum to boost N(E_F) and soften transverse phonons, "
            "reaching Tc ~ 7.5 K vs. 1.70 K in HCP Re (and ~0.015 K in crystalline BCC W)."
        ),
        "application": "High-kinetic-inductance resonators and radiation-tolerant superconducting films",
        "reference_doi": "10.1103/physrevlett.30.92",
        "source_reference": "Collver & Hammond, Phys. Rev. Lett. 30, 92 (1973) — \"Superconductivity in 'Amorphous' Transition-Metal Alloy Films\"",
    },
    # --- 2. CONTINUOUS COMPOSITION & PROPERTY FREEDOM ---
    {
        "id": "borosilicate_composition_freedom",
        "domain_id": "composition_freedom",
        "domain_label": _DOMAIN_LABELS["composition_freedom"],
        "chemical_formula": "NaB3Si3O11",
        "elements": ["Na", "B", "Si", "O"],
        "metric_name": "Single-Phase Composition Span Delta x",
        "unit": "mol%",
        "amorphous_value_display": "~60 mol% (continuous)",
        "crystalline_value_display": "~1.5 mol% (NaBSi3O8 crystal)",
        "amorphous_numeric": 60.0,
        "crystalline_numeric": 1.5,
        "better_direction": "higher",
        "scale_type": "linear",
        "advantage_factor_label": "40x composition window",
        "physical_mechanism": (
            "Flexible corner-sharing SiO4, BO4-, and BO3 polyhedra accommodate arbitrary "
            "Na+/B/Si ratios without periodic lattice strain, allowing continuous tuning "
            "of thermal expansion (down to ~3.3e-6 K^-1) and refractive index."
        ),
        "application": "Low-expansion laboratory/astronomical optics (Pyrex) & nuclear waste immobilization",
        "reference_doi": "10.1016/0022-3093(83)90097-2",
        "source_reference": (
            'Dell, Bray & Xiao, Journal of Non-Crystalline Solids 58, 1 (1983) — '
            '"11B NMR studies and structural modeling of Na2O–B2O3–SiO2 glasses of high soda content"'
        ),
    },
    {
        "id": "geasse_composition_freedom",
        "domain_id": "composition_freedom",
        "domain_label": _DOMAIN_LABELS["composition_freedom"],
        "chemical_formula": "GeAsSe3",
        "elements": ["Ge", "As", "Se"],
        "metric_name": "Single-Phase Alloying Span Delta x",
        "unit": "at.%",
        "amorphous_value_display": "~55 at.% (<r> = 2.0-2.7)",
        "crystalline_value_display": "~1 at.% (GeSe2 / As2Se3)",
        "amorphous_numeric": 55.0,
        "crystalline_numeric": 1.0,
        "better_direction": "higher",
        "scale_type": "linear",
        "advantage_factor_label": "> 50x composition span",
        "physical_mechanism": (
            "Continuous covalent cross-linking of 4-fold Ge, 3-fold As, and 2-fold Se "
            "spans the Phillips-Thorpe rigidity threshold (<r>_c = 2.40) without phase "
            "separation, smoothly tuning mid-IR refractive index (n = 2.4-2.9) and Eg."
        ),
        "application": "Precision-molded mid-IR thermal imaging optics & nonlinear waveguides",
        "reference_doi": "10.1103/physrevb.66.134204",
        "source_reference": "Sen & Aitken, Phys. Rev. B 66, 134204 (2002) — \"Atomic structure and chemical order in Ge-As selenide and sulfoselenide glasses: An x-ray absorption fine structure spectroscopic study\"",
    },
    {
        "id": "igzo_composition_freedom",
        "domain_id": "composition_freedom",
        "domain_label": _DOMAIN_LABELS["composition_freedom"],
        "chemical_formula": "InGaZnO4",
        "elements": ["In", "Ga", "Zn", "O"],
        "metric_name": "High-Mobility Cation Composition Window",
        "unit": "at.%",
        "amorphous_value_display": "~50 at.% (mu_sat > 10 cm^2/Vs)",
        "crystalline_value_display": "~2 at.% (homologous crystal)",
        "amorphous_numeric": 50.0,
        "crystalline_numeric": 2.0,
        "better_direction": "higher",
        "scale_type": "linear",
        "advantage_factor_label": "25x cation window",
        "physical_mechanism": (
            "Unlike discrete homologous InGaO3(ZnO)_m crystals requiring >1000 C, "
            "amorphous IGZO tolerates broad In:Ga:Zn tuning (~50 at.% window with mu_sat > 10 cm^2/Vs) "
            "at room temperature while spherical In 5s orbital overlap preserves uniform carrier mobility."
        ),
        "application": "Large-area flexible OLED/LCD thin-film transistor backplanes",
        "reference_doi": "10.1063/1.2749177",
        "source_reference": "Iwasaki et al., Applied Physics Letters 90, 242114 (2007) — \"Combinatorial approach to thin-film transistors using multicomponent semiconductor channels: An application to amorphous oxide semiconductors in In–Ga–Zn–O system\"",
    },
    # --- 3. ELASTIC STRAIN LIMIT & CORROSION RESISTANCE ---
    {
        "id": "vitreloy1_elastic_strain",
        "domain_id": "mechanical_corrosion",
        "domain_label": _DOMAIN_LABELS["mechanical_corrosion"],
        "chemical_formula": "Zr41.2Ti13.8Cu12.5Ni10Be22.5",
        "elements": ["Zr", "Ti", "Cu", "Ni", "Be"],
        "metric_name": "Room-Temperature Elastic Strain Limit",
        "unit": "%",
        "amorphous_value_display": "~2.0% (1.9 GPa yield)",
        "crystalline_value_display": "~0.2% (crystalline Zr/Ti)",
        "amorphous_numeric": 2.0,
        "crystalline_numeric": 0.2,
        "better_direction": "higher",
        "scale_type": "linear",
        "advantage_factor_label": "10x elastic strain",
        "physical_mechanism": (
            "Absence of crystalline slip planes and dislocations suppresses premature "
            "plastic yielding up to near the ideal shear strength (~G/30), yielding a "
            "~2.0% Hookean elastic strain limit and ~4x higher elastic energy density."
        ),
        "application": "Compliant precision mechanisms, spacecraft springs & sporting goods",
        "reference_doi": "10.1016/0956-716x(94)90598-3",
        "source_reference": (
            'Bruck et al., Scripta Metallurgica et Materialia 30, 429 (1994) — '
            '"Quasi-static constitutive behavior of Zr41.25Ti13.75Ni10Cu12.5Be22.5 '
            'bulk amorphous alloys"'
        ),
    },
    {
        "id": "cofetab_ultrahigh_strength",
        "domain_id": "mechanical_corrosion",
        "domain_label": _DOMAIN_LABELS["mechanical_corrosion"],
        "chemical_formula": "Co43Fe20Ta5.5B31.5",
        "elements": ["Co", "Fe", "Ta", "B"],
        "metric_name": "Uniaxial Compressive Fracture Strength",
        "unit": "GPa",
        "amorphous_value_display": "5.18 GPa (2.0% strain)",
        "crystalline_value_display": "0.55 GPa (BCC/FCC Co-Fe)",
        "amorphous_numeric": 5.18,
        "crystalline_numeric": 0.55,
        "better_direction": "higher",
        "scale_type": "linear",
        "advantage_factor_label": "~9.4x higher strength",
        "physical_mechanism": (
            "Strong directional p-d Co/Fe-B and Ta-B covalent-metallic bonding within "
            "dense icosahedral and trigonal-prismatic clusters eliminates Peierls glide, "
            "pushing strength above 5 GPa while retaining soft magnetic permeability."
        ),
        "application": "Micro-gears, ultra-high-strength actuators & wear-resistant coatings",
        "reference_doi": "10.1038/nmat982",
        "source_reference": (
            'Inoue et al., Nature Mater 2, 661 (2003) — "Cobalt-based bulk glassy alloy '
            'with ultrahigh strength and soft magnetic properties"'
        ),
    },
    {
        "id": "fecrmopc_corrosion",
        "domain_id": "mechanical_corrosion",
        "domain_label": _DOMAIN_LABELS["mechanical_corrosion"],
        "chemical_formula": "Fe50Cr16Mo14P13C7",
        "elements": ["Fe", "Cr", "Mo", "P", "C"],
        "metric_name": "Corrosion Rate in 6 M HCl (303 K)",
        "unit": "mm/yr",
        "amorphous_value_display": "0.002 mm/yr (passive)",
        "crystalline_value_display": "8.5 mm/yr (cryst. Fe-Cr)",
        "amorphous_numeric": 0.002,
        "crystalline_numeric": 8.5,
        "better_direction": "lower",
        "scale_type": "log10",
        "advantage_factor_label": "> 4,000x lower corrosion",
        "physical_mechanism": (
            "Complete absence of grain boundaries, Cr-depleted zones, and carbide "
            "precipitates—combined with P-accelerated formation of a uniform hydrated "
            "Cr-oxyhydroxide passive film—eliminates pitting in concentrated 6 M HCl."
        ),
        "application": "Harsh-acid chemical reactor linings, marine fasteners & bipolar plates",
        "reference_doi": "10.1016/0010-938x(92)90147-u",
        "source_reference": (
            'Habazaki et al., Corrosion Science 33, 225 (1992) — "The corrosion behavior '
            'of amorphous Fe-Cr-Mo-P-C and Fe-Cr-W-P-C alloys in 6 M HCl solution"'
        ),
    },
    # --- 4. ISOTROPIC SUPERIONIC SOLID-STATE CONDUCTIVITY ---
    {
        "id": "li3ps4_superionic",
        "domain_id": "superionic_transport",
        "domain_label": _DOMAIN_LABELS["superionic_transport"],
        "chemical_formula": "Li3PS4",
        "elements": ["Li", "P", "S"],
        "metric_name": "298 K Ionic Conductivity sigma_ion",
        "unit": "S/cm",
        "amorphous_value_display": "2.8 x 10^-4 S/cm",
        "crystalline_value_display": "3.0 x 10^-7 S/cm (gamma-Li3PS4)",
        "amorphous_numeric": 2.8e-4,
        "crystalline_numeric": 3.0e-7,
        "better_direction": "higher",
        "scale_type": "log10",
        "advantage_factor_label": "~930x higher sigma_Li+",
        "physical_mechanism": (
            "Excess molar free volume and a softened, polarizable PS4^3- thiophosphate "
            "anion framework widen Li+ hopping bottlenecks and remove resistive grain "
            "boundaries, lowering activation energy to ~0.35 eV."
        ),
        "application": "All-solid-state Li-metal battery electrolytes",
        "reference_doi": "10.1039/c7ta06067j",
        "source_reference": "Dietrich et al., J. Mater. Chem. A 5, 18111 (2017) — \"Lithium ion conductivity in Li2S–P2S5 glasses – building units and local structure evolution during the crystallization of superionic conductors Li3PS4, Li7P3S11 and Li4P2S7\"",
    },
    {
        "id": "na3ps4_superionic",
        "domain_id": "superionic_transport",
        "domain_label": _DOMAIN_LABELS["superionic_transport"],
        "chemical_formula": "Na3PS4",
        "elements": ["Na", "P", "S"],
        "metric_name": "298 K Ionic Conductivity sigma_ion",
        "unit": "S/cm",
        "amorphous_value_display": "6.0 x 10^-6 S/cm (pure milled glass)",
        "crystalline_value_display": "1.0 x 10^-6 S/cm (tetragonal crystal)",
        "amorphous_numeric": 6.0e-6,
        "crystalline_numeric": 1.0e-6,
        "better_direction": "higher",
        "scale_type": "log10",
        "advantage_factor_label": "6.0x higher sigma_Na+",
        "physical_mechanism": (
            "Pure mechanochemically planetary-ball-milled a-Na3PS4 glass exhibits sigma_Na+ = 6.0 x 10^-6 S/cm "
            "at 25 C (6x higher than equilibrium tetragonal alpha-Na3PS4 at ~10^-6 S/cm) via expanded, "
            "isotropic 3D Na+ interstitial percolation; subsequent controlled crystallization of this glass "
            "precursor into a cubic Na3PS4 glass-ceramic reaches 2.0 x 10^-4 S/cm."
        ),
        "application": "Room-temperature all-solid-state sodium-ion batteries",
        "reference_doi": "10.1038/ncomms1843",
        "source_reference": (
            'Hayashi et al., Nat Commun 3, 856 (2012) — "Superionic glass-ceramic '
            'electrolytes for room-temperature rechargeable sodium batteries"'
        ),
    },
    {
        "id": "agi_agpo3_superionic",
        "domain_id": "superionic_transport",
        "domain_label": _DOMAIN_LABELS["superionic_transport"],
        "chemical_formula": "AgI-AgPO3",
        "elements": ["Ag", "I", "P", "O"],
        "metric_name": "298 K Ionic Conductivity sigma_ion",
        "unit": "S/cm",
        "amorphous_value_display": "5.0 x 10^-3 S/cm (0.5AgI-0.5AgPO3)",
        "crystalline_value_display": "1.0 x 10^-5 S/cm (298 K beta-AgI)",
        "amorphous_numeric": 5.0e-3,
        "crystalline_numeric": 1.0e-5,
        "better_direction": "higher",
        "scale_type": "log10",
        "advantage_factor_label": "500x higher sigma_Ag+",
        "physical_mechanism": (
            "Dissolving soft polarizable AgI clusters expands metaphosphate PO4 chains "
            "and creates interconnected iodide-rich percolation pathways in 0.5AgI-0.5AgPO3 (Ag2PO3I) glass, "
            "achieving 5.0 x 10^-3 S/cm vs. 1.0 x 10^-5 S/cm in 298 K crystalline beta-AgI."
        ),
        "application": "Solid-state electrochemical sensors & superionic glass model systems",
        "reference_doi": "10.1016/0025-5408(78)90149-6",
        "source_reference": "Malugani et al., Materials Research Bulletin 13, 427 (1978) — \"Conductivite ionique dans les verres AgPO3-AgX (X = I.Br.Cl)\"",
    },
    # --- 5. ULTRALOW OPTICAL SCATTER, LIGO COATINGS & HIGH-k DIELECTRICS ---
    {
        "id": "sio2_optical_fiber",
        "domain_id": "optics_dielectrics",
        "domain_label": _DOMAIN_LABELS["optics_dielectrics"],
        "chemical_formula": "SiO2",
        "elements": ["Si", "O"],
        "metric_name": "1550 nm Optical Attenuation",
        "unit": "dB/km",
        "amorphous_value_display": "0.20 dB/km (a-SiO2 fiber)",
        "crystalline_value_display": "150 dB/km (polycryst. quartz)",
        "amorphous_numeric": 0.20,
        "crystalline_numeric": 150.0,
        "better_direction": "lower",
        "scale_type": "log10",
        "advantage_factor_label": "750x lower optical loss",
        "physical_mechanism": (
            "Macroscopic isotropy in vitreous SiO2 eliminates crystalline birefringence "
            "and grain-boundary Mie scattering, reducing fiber attenuation to the "
            "intrinsic Rayleigh density-fluctuation floor of 0.20 dB/km."
        ),
        "application": "Transoceanic telecommunications optical fibers & DUV lithography optics",
        "reference_doi": "10.1049/el:19790077",
        "source_reference": "Miya et al., Electron. Lett. (UK) 15, 106 (1979) — \"Ultimate low-loss single-mode fibre at 1.55 μm\"",
    },
    {
        "id": "ta2o5_ligo_coatings",
        "domain_id": "optics_dielectrics",
        "domain_label": _DOMAIN_LABELS["optics_dielectrics"],
        "chemical_formula": "Ta2O5",
        "elements": ["Ta", "O"],
        "metric_name": "Total Integrated Optical Scatter (532 nm)",
        "unit": "ppm",
        "amorphous_value_display": "< 10 ppm (~6 ppm IBS a-Ta2O5)",
        "crystalline_value_display": "3,360 ppm (crystallized Ta2O5)",
        "amorphous_numeric": 6.0,
        "crystalline_numeric": 3360.0,
        "better_direction": "lower",
        "scale_type": "log10",
        "advantage_factor_label": "> 300x lower scatter",
        "physical_mechanism": (
            "Ion-beam-sputtered amorphous a-Ta2O5 forms continuous corner- and edge-sharing "
            "TaO6 polyhedra without birefringent grain boundaries, achieving ~6 ppm total integrated "
            "optical scatter at 532 nm, whereas thermal crystallization into polycrystalline Ta2O5 "
            "drives scatter to 3,360 ppm in Favaro et al. (2024)."
        ),
        "application": "LIGO gravitational-wave interferometer mirrors & precision laser optics",
        "reference_doi": "10.1088/1361-6382/ad3c8a",
        "source_reference": "Favaro et al., Class. Quantum Grav. 41, 105009 (2024) — \"Reduction of mechanical losses in ion-beam sputtered tantalum oxide thin films via partial crystallization\"",
    },
    {
        "id": "hfsio_gate_dielectric",
        "domain_id": "optics_dielectrics",
        "domain_label": _DOMAIN_LABELS["optics_dielectrics"],
        "chemical_formula": "HfO2-4SiO2",
        "elements": ["Hf", "Si", "O"],
        "metric_name": "Post-Anneal Gate Leakage Current",
        "unit": "A/cm^2",
        "amorphous_value_display": "1.0 x 10^-6 A/cm^2 (900 C)",
        "crystalline_value_display": "1.0 x 10^-2 A/cm^2 (poly-HfO2)",
        "amorphous_numeric": 1.0e-6,
        "crystalline_numeric": 1.0e-2,
        "better_direction": "lower",
        "scale_type": "log10",
        "advantage_factor_label": "10,000x lower leakage",
        "physical_mechanism": (
            "Cross-linking HfO6 units with tetrahedral SiO4 raises crystallization "
            "temperature above 900 C CMOS activation anneals, suppressing conductive "
            "grain-boundary leakage pathways while retaining high permittivity (k ~ 11)."
        ),
        "application": "Sub-nm equivalent-oxide-thickness CMOS MOSFET gate dielectrics",
        "reference_doi": "10.1063/1.1361065",
        "source_reference": (
            'Wilk, Wallace & Anthony, Journal of Applied Physics 89, 5243 (2001) — '
            '"High-κ gate dielectrics: Current status and materials properties '
            'considerations"'
        ),
    },
    {
        "id": "abn_ultralow_k",
        "domain_id": "optics_dielectrics",
        "domain_label": _DOMAIN_LABELS["optics_dielectrics"],
        "chemical_formula": "BN",
        "elements": ["B", "N"],
        "metric_name": "Interconnect Dielectric Constant k",
        "unit": "dimensionless",
        "amorphous_value_display": "1.78 (a-BN @ 100 kHz)",
        "crystalline_value_display": "3.70 (bulk h-BN)",
        "amorphous_numeric": 1.78,
        "crystalline_numeric": 3.70,
        "better_direction": "lower",
        "scale_type": "linear",
        "advantage_factor_label": "52% lower k (k < 2.0)",
        "physical_mechanism": (
            "Disordered sp2/sp3 B-N bonding introduces nanoscale free volume and disrupts "
            "coherent long-range dipole polarizability, slashing k to 1.78 while serving "
            "as a dense grain-boundary-free Cu interconnect diffusion barrier."
        ),
        "application": "Ultra-low-k back-end-of-line (BEOL) nanoelectronics interconnects",
        "reference_doi": "10.1038/s41586-020-2375-9",
        "source_reference": (
            'Hong et al., Nature 582, 511 (2020) — "Ultralow-dielectric-constant '
            'amorphous boron nitride"'
        ),
    },
    # --- 6. SOFT MAGNETISM, ns PHASE-CHANGE & AMORPHOUS TOPOLOGY ---
    {
        "id": "fe78sib_soft_magnet",
        "domain_id": "magnetism_phase_change_topology",
        "domain_label": _DOMAIN_LABELS["magnetism_phase_change_topology"],
        "chemical_formula": "Fe78Si9B13",
        "elements": ["Fe", "Si", "B"],
        "metric_name": "60 Hz Core Power Loss",
        "unit": "W/kg",
        "amorphous_value_display": "0.25 W/kg (Metglas 2605S-2)",
        "crystalline_value_display": "1.00 W/kg (GO Si-steel)",
        "amorphous_numeric": 0.25,
        "crystalline_numeric": 1.00,
        "better_direction": "lower",
        "scale_type": "linear",
        "advantage_factor_label": "~75% lower core loss",
        "physical_mechanism": (
            "Exchange coupling over nanometer lengths randomly averages out local "
            "magnetocrystalline anisotropy (<K1> -> 0) and removes grain-boundary domain "
            "pinning, cutting coercivity to ~2 A/m and transformer core losses by ~75%."
        ),
        "application": "High-efficiency power distribution transformers & high-frequency inductors",
        "reference_doi": "10.1063/1.338823",
        "source_reference": (
            'Liebermann, Journal of Applied Physics 61, 319 (1987) — "Aging kinetics of '
            'magnetic losses in annealed Fe78B13Si9 amorphous-metallic alloy"'
        ),
    },
    {
        "id": "gst225_phase_change",
        "domain_id": "magnetism_phase_change_topology",
        "domain_label": _DOMAIN_LABELS["magnetism_phase_change_topology"],
        "chemical_formula": "Ge2Sb2Te5",
        "elements": ["Ge", "Sb", "Te"],
        "metric_name": "Electrical Resistivity Contrast",
        "unit": "Ohm*cm",
        "amorphous_value_display": "~280 Ohm*cm (amorphous reset)",
        "crystalline_value_display": "~0.01 Ohm*cm (rocksalt FCC set)",
        "amorphous_numeric": 280.0,
        "crystalline_numeric": 0.01,
        "better_direction": "higher",
        "scale_type": "log10",
        "advantage_factor_label": "> 10,000x R contrast (ns)",
        "physical_mechanism": (
            "Reversible umbrella-flip switching between tetrahedral amorphous a-Ge2Sb2Te5 (~280 Ohm*cm) "
            "and metastable FCC rocksalt (~10^-2 Ohm*cm; stable hexagonal h-Ge2Sb2Te5 reaches ~10^-3 Ohm*cm) "
            "toggles p-orbital resonant bonding for >10^4x electrical resistivity contrast on nanosecond timescales."
        ),
        "application": "Non-volatile phase-change memory (PCM) & neuromorphic photonic synapses",
        "reference_doi": "10.1063/1.373041",
        "source_reference": "Friedrich et al., Journal of Applied Physics 87, 4130 (2000) — \"Structural transformations of Ge2Sb2Te5 films studied by electrical resistance measurements\"",
    },
    {
        "id": "sb_monatomic_pcm",
        "domain_id": "magnetism_phase_change_topology",
        "domain_label": _DOMAIN_LABELS["magnetism_phase_change_topology"],
        "chemical_formula": "Sb",
        "elements": ["Sb"],
        "metric_name": "Monatomic Phase-Change Contrast",
        "unit": "Ohm*cm",
        "amorphous_value_display": "0.10 Ohm*cm (50 ns reset)",
        "crystalline_value_display": "1.0 x 10^-4 Ohm*cm (c-Sb)",
        "amorphous_numeric": 0.10,
        "crystalline_numeric": 1.0e-4,
        "better_direction": "higher",
        "scale_type": "log10",
        "advantage_factor_label": "1,000x R contrast (0 seg.)",
        "physical_mechanism": (
            "Nanoconfined monatomic amorphous Sb undergoes Peierls-like bond alternation "
            "that opens a semiconducting gap without compositional stoichiometry drift or "
            "electromigration phase segregation across cycling."
        ),
        "application": "Segregation-free monatomic phase-change memory cells",
        "reference_doi": "10.1038/s41563-018-0110-9",
        "source_reference": (
            'Salinga et al., Nature Mater 17, 681 (2018) — "Monatomic phase change '
            'memory"'
        ),
    },
    {
        "id": "bi2se3_amorphous_topology",
        "domain_id": "magnetism_phase_change_topology",
        "domain_label": _DOMAIN_LABELS["magnetism_phase_change_topology"],
        "chemical_formula": "Bi2Se3",
        "elements": ["Bi", "Se"],
        "metric_name": "Bulk Shunt-Suppressing Resistivity (rho_xx)",
        "unit": "mOhm*cm",
        "amorphous_value_display": "~100 mOhm*cm (70-140 mOhm*cm a-Bi2Se3)",
        "crystalline_value_display": "~1.0 mOhm*cm (bulk-shunted c-Bi2Se3)",
        "amorphous_numeric": 100.0,
        "crystalline_numeric": 1.0,
        "better_direction": "higher",
        "scale_type": "log10",
        "advantage_factor_label": "~100x bulk-shunt suppression",
        "physical_mechanism": (
            "Strong Bi 6p spin-orbit coupling preserves spin-momentum-locked topological surface states "
            "in amorphous Bi2Se3 while structural disorder suppresses bulk shunting (rho_xx ~ 70-140 mOhm*cm, "
            "R_xx ~ 4.3-25 kOhm/sq, n_3D = 1.9 x 10^19 cm^-3, low bulk carrier mobility mu = 21.8 cm^2/Vs) "
            "relative to Se-vacancy-shunted crystalline Bi2Se3 (~1.0 mOhm*cm)."
        ),
        "application": "Wafer-scale amorphous topological insulator spintronics & SOT-MRAM",
        "reference_doi": "10.1038/s41563-022-01458-0",
        "source_reference": (
            'Corbae et al., Nat. Mater. 22, 200 (2023) — "Observation of '
            'spin-momentum locked surface states in amorphous Bi2Se3"'
        ),
    },
]


def _normalize_symbol(symbol: str) -> str:
    """Normalize an element symbol query (e.g. 'bi' or ' Bi ') to canonical title case."""
    cleaned = symbol.strip()
    if not cleaned:
        return ""
    return cleaned[0].upper() + cleaned[1:].lower()


def get_advantages_for_element(symbol: str) -> List[Dict[str, Any]]:
    """Return compact crystal-vs-amorphous advantage summaries involving ``symbol``."""
    target = _normalize_symbol(symbol)
    if not target:
        return []
    return [
        {
            "id": entry["id"],
            "domain_id": entry["domain_id"],
            "domain_label": entry["domain_label"],
            "chemical_formula": entry["chemical_formula"],
            "metric_name": entry["metric_name"],
            "unit": entry["unit"],
            "amorphous_value_display": entry["amorphous_value_display"],
            "crystalline_value_display": entry["crystalline_value_display"],
            "better_direction": entry["better_direction"],
            "advantage_factor_label": entry["advantage_factor_label"],
            "physical_mechanism": entry["physical_mechanism"],
            "application": entry["application"],
            "reference_doi": entry["reference_doi"],
            "source_reference": entry["source_reference"],
        }
        for entry in AMORPHOUS_VS_CRYSTALLINE_BENCHMARKS
        if target in entry["elements"]
    ]


def get_advantage_payload() -> Dict[str, Any]:
    """Return the complete JSON-serializable payload for View 2 and Step 6 export."""
    return {
        "domains": ADVANTAGE_DOMAINS,
        "benchmarks": AMORPHOUS_VS_CRYSTALLINE_BENCHMARKS,
    }
