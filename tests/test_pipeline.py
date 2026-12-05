"""Unit, Integration, and Runtime Tests for the Amorphous Periodic Table Pipeline (Steps 1-6; 14 Tests)."""

from __future__ import annotations

import json
import os
import sqlite3
import unittest
from pathlib import Path

for _blas_var in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ.setdefault(_blas_var, "1")

from src.step2_parse_normalize import (
    format_iupac_formula,
    is_element_tetrahedral_former,
    is_purely_organic,
    parse_chemical_formula,
)


ROOT = Path(__file__).resolve().parent.parent


class TestAmorphousPeriodicTablePipeline(unittest.TestCase):
    """End-to-end verification of Steps 1 through 6 and post-scratch-audit regression gates."""

    def test_step1_raw_records(self) -> None:
        raw_path = ROOT / "data" / "raw_amorphous_records.json"
        self.assertTrue(raw_path.exists(), "data/raw_amorphous_records.json must exist")
        payload = json.loads(raw_path.read_text(encoding="utf-8"))
        records = payload["records"]
        self.assertEqual(len(records), 252)

        classes = {r["material_class"] for r in records}
        for expected_cls in ("Oxide", "Chalcogenide", "Metallic Glass", "Covalent Network", "Halide"):
            self.assertIn(expected_cls, classes)

        for r in records:
            self.assertTrue(r["chemical_formula"])
            self.assertGreater(len(r["constituents"]), 0)
            self.assertTrue(r["amorphous_verification_technique"])
            self.assertTrue(r["doi"])

    def test_step2_parser_and_organic_filter_unit(self) -> None:
        # Stoichiometric normalization test
        fracs = parse_chemical_formula("Na2O-CaO-5SiO2")
        self.assertAlmostEqual(sum(fracs.values()), 1.0, places=5)
        self.assertAlmostEqual(fracs["Na"], 2 / 20, places=4)
        self.assertAlmostEqual(fracs["Ca"], 1 / 20, places=4)
        self.assertAlmostEqual(fracs["Si"], 5 / 20, places=4)
        self.assertAlmostEqual(fracs["O"], 12 / 20, places=4)

        # Parenthesized & bracketed formula expansion (Section 4.4 / 5.4)
        ca_po3_2 = parse_chemical_formula("Ca(PO3)2")
        cao_p2o5 = parse_chemical_formula("CaO-P2O5")
        for el in ("Ca", "P", "O"):
            self.assertAlmostEqual(ca_po3_2[el], cao_p2o5[el], places=5)
        self.assertEqual(
            format_iupac_formula("Ca(PO3)2", ca_po3_2),
            format_iupac_formula("CaO-P2O5", cao_p2o5),
        )

        b_ca_p = parse_chemical_formula("B2O3-Ca(PO3)2")
        self.assertAlmostEqual(b_ca_p["B"], 2 / 14, places=5)
        self.assertAlmostEqual(b_ca_p["Ca"], 1 / 14, places=5)
        self.assertAlmostEqual(b_ca_p["P"], 2 / 14, places=5)
        self.assertAlmostEqual(b_ca_p["O"], 9 / 14, places=5)

        bmg_parens = parse_chemical_formula("(Zr0.5Cu0.5)90Al10")
        self.assertAlmostEqual(bmg_parens["Zr"], 0.45, places=5)
        self.assertAlmostEqual(bmg_parens["Cu"], 0.45, places=5)
        self.assertAlmostEqual(bmg_parens["Al"], 0.10, places=5)

        # Fraction + LCM/GCD empirical reduction (Section 4.4 / 5.4)
        f_libs1 = parse_chemical_formula("Li2B2S4")
        f_libs2 = parse_chemical_formula("Li2S-B2S3")
        self.assertEqual(format_iupac_formula("Li2B2S4", f_libs1), "LiBS2")
        self.assertEqual(format_iupac_formula("Li2S-B2S3", f_libs2), "LiBS2")

        f_cord1 = parse_chemical_formula("2MgO-2Al2O3-5SiO2")
        f_cord2 = parse_chemical_formula("Mg2Al4Si5O18")
        self.assertEqual(format_iupac_formula("2MgO-2Al2O3-5SiO2", f_cord1), "Mg2Al4Si5O18")
        self.assertEqual(format_iupac_formula("Mg2Al4Si5O18", f_cord2), "Mg2Al4Si5O18")

        # Organic filter positive & negative tests
        self.assertTrue(is_purely_organic(["C", "H", "O"], "Organic Glass"))
        self.assertTrue(is_purely_organic(["C", "H"], "Covalent Network"))
        self.assertFalse(is_purely_organic(["C"], "Covalent Network"))  # ta-C
        self.assertFalse(is_purely_organic(["Si", "C"], "Covalent Network"))  # a-SiC
        self.assertFalse(is_purely_organic(["Si", "O", "C"], "Covalent Network"))  # SiOC
        self.assertFalse(is_purely_organic(["Fe", "P", "C"], "Metallic Glass"))

        # Central tetrahedral flag unit test (Resolution A3 & Section 4.1 / 5.1)
        self.assertTrue(is_element_tetrahedral_former("Si", "SiO4 tetrahedra (CN=4)", "Oxide"))
        self.assertFalse(is_element_tetrahedral_former("O", "Bridging oxygen Si-O-Si (CN=2)", "Oxide"))
        self.assertFalse(is_element_tetrahedral_former("Na", "Modifier cation (CN=6)", "Oxide"))
        # Regression test: 'polytetrahedral', 'quasi-tetrahedral', and 'tetrahedral interstices' must never be flagged as CN=4
        self.assertFalse(
            is_element_tetrahedral_former("Al", "Polytetrahedral cluster (CN=12)", "Metallic Glass")
        )
        self.assertFalse(
            is_element_tetrahedral_former("Si", "Quasi-tetrahedral p-d bonding (CN=8-9)", "Metallic Glass")
        )
        self.assertFalse(
            is_element_tetrahedral_former(
                "Be",
                "Tightly packed small-atom icosahedral/tetrahedral interstices (CN=9-10)",
                "Oxide",
            )
        )
        self.assertFalse(
            is_element_tetrahedral_former("B", "Planar BS3 triangles and borthiin rings (CN=3)", "Chalcogenide")
        )
        self.assertTrue(
            is_element_tetrahedral_former("B", "BS4 tetrahedra (CN=4)", "Chalcogenide")
        )

    def test_step2_amorphous_systems_json(self) -> None:
        norm_path = ROOT / "amorphous_systems.json"
        self.assertTrue(norm_path.exists(), "amorphous_systems.json must exist")
        payload = json.loads(norm_path.read_text(encoding="utf-8"))
        self.assertEqual(payload["metadata"]["filtered_organic_records_count"], 5)

        systems = payload["systems"]
        self.assertGreaterEqual(len(systems), 150)

        # Ensure 100% unique IUPAC formulas
        formulas = [s["formula"] for s in systems]
        self.assertEqual(len(formulas), len(set(formulas)), "All normalized IUPAC formulas must be unique")

        for sys_entry in systems:
            self.assertNotEqual(sys_entry["material_class"], "Organic Glass")
            els = sys_entry["elements"]
            total_frac = sum(e["atomic_fraction"] for e in els)
            self.assertAlmostEqual(total_frac, 1.0, places=4)
            if sys_entry["material_class"] == "Metallic Glass":
                self.assertEqual(
                    sys_entry["system_tetrahedral_flag"],
                    0,
                    f"Metallic glass {sys_entry['formula']} must have system_tetrahedral_flag=0",
                )
            for e in els:
                if e["element_symbol"] in {"O", "S", "Se", "Te", "F", "Cl", "Br", "I", "Na", "K", "Rb", "Cs", "Ca", "Sr", "Ba"}:
                    self.assertEqual(
                        e["tetrahedral_coordination_flag"],
                        0,
                        f"Anion/modifier {e['element_symbol']} must have tetrahedral_coordination_flag=0 per Resolution A3",
                    )
            self.assertIn(
                sys_entry.get("synthesis_regime"),
                {"bulk_melt_quenched", "rapid_quenched_ribbon", "vapor_thin_film", "chemical_solid_state"},
                f"System {sys_entry['formula']} must have a valid synthesis_regime",
            )
            self.assertTrue(sys_entry.get("synthesis_regime_label"))

    def test_step3_sqlite_database_and_indexes(self) -> None:
        db_path = ROOT / "amorphous_materials.db"
        self.assertTrue(db_path.exists(), "amorphous_materials.db must exist")

        conn = sqlite3.connect(str(db_path))
        try:
            cur = conn.cursor()
            cur.execute("SELECT COUNT(*) FROM materials")
            mat_count = cur.fetchone()[0]
            self.assertGreaterEqual(mat_count, 150)

            cur.execute("SELECT COUNT(*) FROM material_elements")
            el_count = cur.fetchone()[0]
            self.assertGreater(el_count, 400)

            # Verify no parenthetical disambiguation needed in formula column
            cur.execute("SELECT COUNT(*) FROM materials WHERE formula LIKE '%(%'")
            self.assertEqual(cur.fetchone()[0], 0)

            # Verify 0 tetrahedral flags in Metallic Glasses
            cur.execute(
                """
                SELECT COUNT(*)
                FROM material_elements me
                JOIN materials m ON m.id = me.material_id
                WHERE m.class = 'Metallic Glass' AND me.tetrahedral_coordination_flag = 1
                """
            )
            self.assertEqual(cur.fetchone()[0], 0)

            # Verify required columns in materials
            cur.execute("PRAGMA table_info(materials)")
            mat_cols = {row[1] for row in cur.fetchall()}
            for col in (
                "id",
                "formula",
                "class",
                "verification_method",
                "reference_doi",
                "synthesis_regime",
                "synthesis_regime_label",
                "tg_K",
                "tx_K",
                "delta_tx_K",
                "log10_rc_K_per_s",
                "foundational_theory_doi",
                "foundational_theory_reference",
            ):
                self.assertIn(col, mat_cols)

            # Verify required columns in material_elements
            cur.execute("PRAGMA table_info(material_elements)")
            me_cols = {row[1] for row in cur.fetchall()}
            for col in ("material_id", "element_symbol", "atomic_fraction", "tetrahedral_coordination_flag"):
                self.assertIn(col, me_cols)

            # Verify explicit named index usage
            cur.execute("EXPLAIN QUERY PLAN SELECT * FROM materials WHERE formula = 'SiO2'")
            plan_f = " ".join(str(r) for r in cur.fetchall())
            self.assertIn("idx_materials_formula", plan_f)

            cur.execute("EXPLAIN QUERY PLAN SELECT * FROM material_elements WHERE element_symbol = 'Si'")
            plan_e = " ".join(str(r) for r in cur.fetchall())
            self.assertIn("idx_material_elements_symbol", plan_e)
        finally:
            conn.close()

    def test_step4_statistical_analysis(self) -> None:
        stats_path = ROOT / "data" / "statistical_analysis_results.json"
        self.assertTrue(stats_path.exists())
        data = json.loads(stats_path.read_text(encoding="utf-8"))

        self.assertEqual(data["metadata"]["total_unique_elements"], 78)
        ranked = data["element_ranking_by_induction_score"]
        self.assertEqual(len(ranked), data["metadata"]["total_unique_elements"])

        # Verify co-occurrence symmetry on top15 matrix
        rows = data["top15_co_occurrence_matrix"]["rows"]
        n = len(rows)
        for i in range(n):
            for j in range(n):
                self.assertEqual(rows[i]["counts"][j], rows[j]["counts"][i])

        # Verify primary tetrahedral network formers sub-analysis
        prim_list = data["tetrahedral_sub_analysis"]["primary_tetrahedral_network_formers"]
        prim_els = {e["element_symbol"] for e in prim_list}
        self.assertEqual(prim_els, {"Si", "Ge", "P", "B", "As"})

        prim_by_sym = {e["element_symbol"]: e for e in prim_list}
        self.assertAlmostEqual(prim_by_sym["Si"]["non_metallic_tetrahedral_ratio"], 1.0, places=5)
        self.assertAlmostEqual(prim_by_sym["Ge"]["non_metallic_tetrahedral_ratio"], 1.0, places=5)
        # P is tetrahedral in 21/22 non-metallic systems (all 19 oxide/chalcogenide + 2 covalent pnictides; elemental a-P is pyramidal CN=3)
        self.assertAlmostEqual(prim_by_sym["P"]["non_metallic_tetrahedral_ratio"], 21 / 22, places=5)

        # Verify complete 6-group partition across all 78 unique elements
        partition_counts = data["tetrahedral_sub_analysis"]["partition_counts"]
        self.assertEqual(partition_counts["primary_tetrahedral_network_formers"], 5)
        self.assertEqual(partition_counts["bridging_anion_network_formers"], 7)
        self.assertEqual(partition_counts["secondary_conditional_tetrahedral_elements"], 12)
        self.assertEqual(partition_counts["non_tetrahedral_oxide_chalcogenide_intermediates"], 11)
        self.assertEqual(partition_counts["metallic_cluster_host_intermediates"], 15)
        self.assertEqual(partition_counts["network_modifiers"], 28)
        self.assertEqual(
            partition_counts["total_partitioned_elements"],
            data["metadata"]["total_unique_elements"],
        )

        # Verify multicomponent_mean_atomic_fraction is tracked separately from monatomic films (Section 4.5)
        ranked_by_sym = {e["element_symbol"]: e for e in ranked}
        self.assertLess(
            ranked_by_sym["Sb"]["multicomponent_mean_atomic_fraction"],
            ranked_by_sym["Sb"]["mean_atomic_fraction"],
        )

        # Verify every element's category_derivation_rule is strictly positive-evidence-backed and crystal-chemically transparent
        for e in ranked:
            self.assertNotIn(
                ": 0 modifier",
                e["category_derivation_rule"],
                f"Element {e['element_symbol']} should not have a ': 0 modifier' fallback rule",
            )
            self.assertNotIn(
                "Derived from SQLite",
                e["category_derivation_rule"],
                f"Element {e['element_symbol']} should have a crystal-chemical explanation rather than circular 'Derived from SQLite'",
            )
            if e["structural_category"] == "Modifier":
                self.assertGreaterEqual(
                    e["role_breakdown"].get("Network Modifier / Charge Compensator", 0)
                    + e["role_breakdown"].get("BMG Large-Atom Host / Topological Cage", 0),
                    1,
                    f"Modifier {e['element_symbol']} must have >= 1 Network Modifier / Charge Compensator or BMG Large-Atom Host / Topological Cage role in SQLite",
                )

    def test_step5_markdown_report(self) -> None:
        from src.step5_generate_report import CRYSTALLINE_TO_AMORPHOUS_CONVERSION_EXAMPLES

        report_path = ROOT / "amorphous_periodic_table_report.md"
        self.assertTrue(report_path.exists())
        content = report_path.read_text(encoding="utf-8")
        self.assertIn("Ranked List of Elements by Capability to Induce Amorphous Phase Formation", content)
        self.assertIn("Classification Table: Network Formers, Intermediates, and Modifiers", content)
        self.assertIn("Specific System Examples: Conversion of Crystalline-Prone Alloys", content)
        self.assertIn("Aluminosilicate / SiAlON Tetrahedral Co-Network", content)
        self.assertIn("Au75Si25", content)
        self.assertIn("Pd40Ni40P20", content)
        self.assertIn("$5 + 7 + 12 + 11 + 15 + 28 = 78$", content)
        self.assertIn("All Intermediates Combined, $N=38$", content)
        self.assertIn("Dataset Breakdown by Synthesis Regime", content)
        self.assertIn("14 peer-reviewed experimental benchmark conversions", content)

        # Step 8.1 verification gate: Every conversion example DOI in step5_generate_report.py must exist in verified_doi_registry.json
        registry_path = ROOT / "data" / "verified_doi_registry.json"
        registry_payload = json.loads(registry_path.read_text(encoding="utf-8"))
        registry_by_doi = {k.lower(): v for k, v in registry_payload["verified_dois"].items()}
        for ex in CRYSTALLINE_TO_AMORPHOUS_CONVERSION_EXAMPLES:
            doi = ex["doi"].strip().lower()
            self.assertIn(doi, registry_by_doi, f"Conversion example DOI {doi} ({ex['amorphous_system']}) must be in verified_doi_registry.json")
            reg = registry_by_doi[doi]
            self.assertEqual(reg.get("http_status"), 200)
            self.assertTrue(reg.get("title"))

    def test_step6_interactive_and_static_periodic_table(self) -> None:
        # Bug 1 & Bug 4 checks: run_pipeline import, zero-arg build_periodic_table_118(), and local baseline_elements_118.json
        from run_pipeline import main as run_pipeline_main
        from src.step6_build_periodic_table_data import (
            DEFAULT_REFERENCE_JSON_PATH,
            build_periodic_table_118,
            build_periodic_table_118_dataset,
        )

        self.assertTrue(callable(run_pipeline_main))
        self.assertIs(build_periodic_table_118, build_periodic_table_118_dataset)

        step6_src = (ROOT / "src" / "step6_build_periodic_table_data.py").read_text(encoding="utf-8")
        self.assertNotIn("mag_periodic_table", step6_src, "No external repo path should remain in step6_build_periodic_table_data.py")

        built_payload = build_periodic_table_118()
        self.assertEqual(len(built_payload["elements"]), 118)
        self.assertTrue(DEFAULT_REFERENCE_JSON_PATH.exists(), "Local data/baseline_elements_118.json must exist inside repo")

        ptable_json = ROOT / "data" / "amorphous_periodic_table_118.json"
        poster_png = ROOT / "amorphous_periodic_table.png"
        index_html = ROOT / "index.html"

        self.assertTrue(ptable_json.exists(), "118-element periodic table JSON must exist")
        self.assertTrue(poster_png.exists(), "Static 300 DPI PNG poster must exist")
        self.assertTrue(index_html.exists(), "Interactive index.html must exist")

        payload = json.loads(ptable_json.read_text(encoding="utf-8"))
        elements = payload["elements"]
        self.assertEqual(len(elements), 118, "All 118 elements (Z=1..118) must be present")

        full_els = [e for e in elements if e["fill_mode"] == "full"]
        half_els = [e for e in elements if e["fill_mode"] == "half"]
        none_els = [e for e in elements if e["fill_mode"] == "none"]
        tet_els = [e for e in elements if e["has_tetrahedral_motif"]]

        self.assertEqual(len(full_els), 50, "Exactly 50 elements must have full cell fill (make amorphous phase possible)")
        self.assertEqual(len(half_els), 28, "Exactly 28 elements must have diagonal half cell fill (part of reported systems)")
        self.assertEqual(len(none_els), 40, "Exactly 40 elements must have none/white fill (unreported)")
        self.assertEqual(len(tet_els), 17, "Exactly 17 elements must have verified 4-coordinate tetrahedral motifs")

        # Bug 2 check: Verify every JS-accessed property exists on all 118 elements
        required_el_keys = {
            "category_code",
            "category_title",
            "system_frequency",
            "tetrahedral_fraction",
            "stoichiometry_stats",
            "partner_diversity",
            "role_counts",
            "top_cooccurring_partners",
            "top_correlations",
            "conversion_examples",
            "electron_configuration",
            "chemical_series",
            "electronegativity_pauling",
            "atomic_radius_pm",
            "crystalline_reference",
        }
        required_motif_keys = {
            "motif_id",
            "motif_label",
            "typical_coordination",
            "prototype_unit",
            "description",
        }
        required_sys_keys = {
            "formula",
            "raw_formula",
            "material_class",
            "synthesis_regime",
            "synthesis_regime_label",
            "atomic_fraction",
            "tetrahedral_coordination_flag",
            "element_role",
            "coordination_environment",
            "verification_method",
            "reference_doi",
            "doi_url",
            "source_reference",
            "crystalline_conversion_note",
        }

        for e in elements:
            self.assertTrue(required_el_keys.issubset(e.keys()), f"Missing JS keys on {e['symbol']}")
            self.assertTrue(required_motif_keys.issubset(e["motif_3d"].keys()), f"Missing motif_3d JS keys on {e['symbol']}")

        # Verify every active element (full or half) has >= 1 verified system and non-empty correlations when partners > 0
        for e in full_els + half_els:
            self.assertGreaterEqual(e["occurrence_count"], 1, f"{e['symbol']} must have >= 1 verified system")
            self.assertEqual(len(e["verified_systems"]), e["occurrence_count"])
            for s in e["verified_systems"]:
                self.assertTrue(required_sys_keys.issubset(s.keys()), f"Missing system JS keys on {e['symbol']}")
                self.assertTrue(s["doi_url"].startswith("https://doi.org/") or s["doi_url"].startswith("http"))
            if e["partner_diversity"] > 0:
                self.assertGreaterEqual(len(e["top_cooccurring_partners"]), 1)
                self.assertIn("cooccurrence_count", e["top_cooccurring_partners"][0])
                self.assertGreaterEqual(len(e["top_correlations"]), 1, f"{e['symbol']} must have populated top_correlations")
                c0 = e["top_correlations"][0]
                self.assertIn("pearson_phi", c0)
                self.assertIn("stoichiometric_r", c0)
                self.assertIn("normalized_mutual_info", c0)

        # Verify PNG poster size and non-trivial dimensions
        self.assertGreater(poster_png.stat().st_size, 500_000, "300 DPI poster PNG should be > 500 KB")

        # Bug 3 check: Verify interactive HTML embeds 118-element dataset, dynamic class & synthesis regime counts, and deduplicated SRO map
        html_text = index_html.read_text(encoding="utf-8")
        self.assertIn("window.AMORPHOUS_DATA =", html_text)
        self.assertIn(".el-cell.fill-full", html_text)
        self.assertIn(".el-cell.fill-half", html_text)
        self.assertIn("linear-gradient", html_text)
        self.assertIn("THREE.WebGLRenderer", html_text)
        self.assertIn("corner_sharing_tetrahedra", html_text)
        self.assertIn("icosahedral_cluster_cn12", html_text)
        class_counts = {c["class"]: c["cnt"] for c in payload["metadata"]["class_summary"]}
        self.assertIn(f"Oxides ({class_counts['Oxide']} sys)", html_text)
        self.assertIn(f"Chalcogenides ({class_counts['Chalcogenide']} sys)", html_text)
        self.assertIn(f"Metallic Glasses ({class_counts['Metallic Glass']} sys)", html_text)
        self.assertIn(f"Covalent ({class_counts['Covalent Network']} sys)", html_text)
        self.assertIn(f"Halides ({class_counts['Halide']} sys)", html_text)
        self.assertIn("regime:bulk_melt_quenched", html_text)
        self.assertIn("regime:rapid_quenched_ribbon", html_text)
        self.assertIn("regime:vapor_thin_film", html_text)
        self.assertIn("regime:chemical_solid_state", html_text)
        self.assertIn("systems_sro_by_formula", html_text)

    def test_step7_doi_verification_and_sro_mro_characterization(self) -> None:
        """Verify 100% Crossref/OpenAlex DOI audit, Hellman & major research group systems, provenance indicators, and composition-weighted SRO/MRO characterization."""
        from src.structural_characterization_data import compute_system_structural_characterization

        registry_path = ROOT / "data" / "verified_doi_registry.json"
        self.assertTrue(registry_path.exists(), "data/verified_doi_registry.json must exist")
        registry_payload = json.loads(registry_path.read_text(encoding="utf-8"))
        registry_by_doi = {k.lower(): v for k, v in registry_payload["verified_dois"].items()}
        self.assertGreaterEqual(len(registry_by_doi), 225)

        systems_path = ROOT / "amorphous_systems.json"
        systems_payload = json.loads(systems_path.read_text(encoding="utf-8"))
        systems = systems_payload["systems"]
        self.assertEqual(len(systems), 247, "Must have 247 normalized inorganic amorphous systems")

        # 1. Verify Frances Hellman Group, major research group, and newly added 6 element amorphous systems
        formulas_set = {s["formula"] for s in systems}
        expected_landmark_systems = {
            # Hellman Group & topological amorphous solids
            "Bi2Se3",
            "FeGe",
            "FeGe3",
            "FeSi",
            "Fe3Si7",
            "CoSi",
            "CoGe",
            "MnSi",
            "Cr3Si7",
            "Gd7Si43",
            "Tb3Si17",
            "Gd3Ge17",
            "Si",
            # Phase-change & chalcogenide networks (Wuttig/Salinga, Sen, Massobrio)
            "Bi2Te3",
            "Sb2Te3",
            "Sb2S3",
            "Ag5In5Sb60Te30",
            "GeSe3",
            # Binary & transparent oxide thin films (Benmore, Petkov, Bassiri/LIGO, Hosono/Wager)
            "Al2O3",
            "TiO2",
            "Ta2O5",
            "HfO2",
            "ZrO2",
            "ZnSnO3",
            "In2O3",
            # Transition-metal sulfides & superconducting metal-metalloid films (Kortright/Bienenstock, Hertel/Dynes)
            "MoS3",
            "MoS2",
            "MoGe",
            "NbSi",
            # Landmark BMG & isotopic neutron diffraction benchmarks (Inoue, Ma/Sheng, Sváb, Lamparter/Steeb)
            "Zr50Cu40Al10",
            "Pd40Ni10Cu30P20",
            "Nb38Ni62",
            "Hf50Cu50",
            "Co80B20",
            "Mg70Zn30",
            # Step 8.2 newly added 6 element glasses (Eu, Br, Tl, Os, Th, U)
            "Eu2B4PbO10",
            "ZnBr2",
            "TlAsSe2",
            "OsO2",
            "BaYbThZnF11",
            "Na2USi2O8",
            # Wave 2/3 canonical archetypes (Hg, Se, S, Bi, Ga, H2O)
            "HgGeS3",
            "Se",
            "S",
            "Bi",
            "Ga",
            "H2O",
        }
        for exp_formula in expected_landmark_systems:
            self.assertIn(exp_formula, formulas_set, f"Landmark amorphous system {exp_formula} must be in amorphous_systems.json")

        # 2. Verify every single system in amorphous_systems.json has a verified DOI in the registry
        #    with HTTP 200 status, non-empty verified paper title, and matching publication year & author surname
        exp_bench_count = 0
        comp_recon_count = 0
        for sys_entry in systems:
            doi = sys_entry["reference_doi"].strip().lower()
            self.assertIn(doi, registry_by_doi, f"DOI {doi} for {sys_entry['formula']} must be in verified_doi_registry.json")
            reg = registry_by_doi[doi]
            self.assertEqual(reg.get("http_status"), 200, f"DOI {doi} must have HTTP 200 status in Crossref/OpenAlex")
            self.assertTrue(reg.get("title"), f"DOI {doi} must have a verified paper title")
            self.assertTrue(sys_entry.get("paper_title"), f"System {sys_entry['formula']} must have paper_title populated")
            year_str = str(reg.get("year", ""))
            if year_str and year_str != "None":
                self.assertIn(
                    year_str,
                    sys_entry["source_reference"],
                    f"System {sys_entry['formula']} source_reference '{sys_entry['source_reference']}' must contain verified year {year_str}",
                )

            # 3. Verify SRO/MRO structural characterization, explicit provenance indicators, and schema deduplication
            sc = sys_entry.get("structural_characterization")
            self.assertIsInstance(sc, dict, f"System {sys_entry['formula']} must have structural_characterization dict")
            self.assertIn("provenance", sc, f"Missing provenance block in structural_characterization for {sys_entry['formula']}")
            prov = sc["provenance"]
            self.assertIsInstance(prov.get("is_direct_experimental_benchmark"), bool)
            self.assertIn(
                prov.get("overall_type"),
                {"direct_experimental_benchmark", "composition_weighted_reconstruction"},
            )
            self.assertTrue(prov.get("composition_weighting_note"))
            if prov["is_direct_experimental_benchmark"]:
                exp_bench_count += 1
            else:
                comp_recon_count += 1
            self.assertTrue(prov.get("overall_badge"))
            self.assertTrue(prov.get("benchmark_reference"))
            self.assertGreaterEqual(prov.get("total_pair_count", 0), 1)
            self.assertGreaterEqual(prov.get("experimental_pair_count", 0), 0)

            # Verify duplicate alias arrays were removed
            self.assertNotIn("ring_voronoi_topology", sc)
            self.assertNotIn("sq_curve_points", sc["diffraction_sq"])
            self.assertNotIn("gr_curve_points", sc["rdf_gr"])
            self.assertNotIn("angle_distribution_points", sc["bond_angle_distribution"])
            self.assertNotIn("distribution", sc["ring_or_voronoi_distribution"])

            for req_sc_key in (
                "diffraction_sq",
                "rdf_gr",
                "bond_angle_distribution",
                "ring_or_voronoi_distribution",
            ):
                self.assertIn(req_sc_key, sc, f"Missing {req_sc_key} in structural_characterization for {sys_entry['formula']}")
                sec = sc[req_sc_key]
                self.assertIn("source_type", sec)
                self.assertIn("source_badge", sec)
                self.assertIn("source_detail", sec)
            self.assertGreater(sc["diffraction_sq"]["q1_inv_A"], 0.5)
            self.assertGreater(sc["rdf_gr"]["r1_A"], 1.0)
            self.assertGreater(len(sc["diffraction_sq"]["curve_points"]), 10)
            self.assertGreater(len(sc["rdf_gr"]["curve_points"]), 10)
            self.assertGreater(len(sc["bond_angle_distribution"]["curve_points"]), 10)
            self.assertGreaterEqual(len(sc["ring_or_voronoi_distribution"]["bars"]), 3)
            for pair_entry in sc["rdf_gr"].get("partial_pairs", []):
                self.assertIn("pair_source", pair_entry)
                self.assertIn("composition_weight", pair_entry)
                self.assertGreater(pair_entry["composition_weight"], 0.0)

        self.assertGreaterEqual(exp_bench_count, 35, "At least 35 systems must have direct experimental SRO/MRO benchmarks")
        self.assertGreaterEqual(comp_recon_count, 150, "Remaining systems must be flagged as composition-weighted reconstructions")

        # 3b. Verify genuine composition-sensitivity of S(Q), g(r), P(theta), and ring distribution
        sc_high_na = compute_system_structural_characterization(
            "Na4SiO4",
            "2Na2O-SiO2",
            "Oxide",
            atomic_fractions={"Na": 4 / 9, "Si": 1 / 9, "O": 4 / 9},
            coord_map={"Na": "Modifier cation (CN=6)", "Si": "SiO4 tetrahedra (CN=4)", "O": "Non-bridging oxygen"},
        )
        sc_low_na = compute_system_structural_characterization(
            "Na2Si4O9",
            "Na2O-4SiO2",
            "Oxide",
            atomic_fractions={"Na": 2 / 15, "Si": 4 / 15, "O": 9 / 15},
            coord_map={"Na": "Modifier cation (CN=6)", "Si": "SiO4 tetrahedra (CN=4)", "O": "Bridging oxygen"},
        )
        self.assertNotEqual(
            sc_high_na["diffraction_sq"]["q1_inv_A"],
            sc_low_na["diffraction_sq"]["q1_inv_A"],
            "S(Q) FSDP Q1 must shift with Na/Si stoichiometric ratio",
        )
        self.assertNotEqual(
            sc_high_na["rdf_gr"]["curve_points"],
            sc_low_na["rdf_gr"]["curve_points"],
            "g(r) curve points must vary with stoichiometric pair weights",
        )
        self.assertNotEqual(
            sc_high_na["ring_or_voronoi_distribution"]["bars"],
            sc_low_na["ring_or_voronoi_distribution"]["bars"],
            "Ring size distribution must shift with modifier-to-former ratio",
        )

        # 4. Verify zero off-topic / banned DOI prefixes exist anywhere in amorphous_systems.json or verified_doi_registry.json
        banned_doi_prefixes = (
            "10.1520/",  # ASTM industrial specifications
            "10.4271/",  # SAE aerospace specifications
            "10.22541/", # Authorea preprints
            "10.32657/", # Institutional repository theses
            "10.1016/b978-0-408-70932-3", # Smithells Metals Reference Book chapters
            "10.1007/10717201", # Landolt-Börnstein chapters
            "10.1021/bk-", # ACS Symposium Series
            "10.1149/ma", # ECS Meeting Abstracts
            "10.1093/clinchem/", # Clinical chemistry
            "10.1016/j.Watres.", # Water research
        )
        for sys_entry in systems:
            doi_low = sys_entry["reference_doi"].strip().lower()
            for bad_prefix in banned_doi_prefixes:
                self.assertFalse(
                    doi_low.startswith(bad_prefix.lower()),
                    f"System {sys_entry['formula']} has banned off-topic DOI {doi_low}",
                )

        # 5. Verify data/amorphous_periodic_table_118.json embeds verified paper_title,
        #    structural_characterization_summary provenance counts, and full shared_systems on co-occurrences
        ptable_payload = json.loads((ROOT / "data" / "amorphous_periodic_table_118.json").read_text(encoding="utf-8"))
        el_by_sym = {e["symbol"]: e for e in ptable_payload["elements"]}
        for new_sym in ("Eu", "Br", "Tl", "Os", "Th", "U"):
            self.assertTrue(el_by_sym[new_sym]["in_amorphous_dataset"], f"Element {new_sym} must be active in amorphous_periodic_table_118.json")
            self.assertGreaterEqual(el_by_sym[new_sym]["occurrence_count"], 1)

        for el in ptable_payload["elements"]:
            if el["occurrence_count"] > 0:
                self.assertIn("structural_characterization_summary", el)
                sro_sum = el["structural_characterization_summary"]
                self.assertTrue(
                    sro_sum.get("has_structural_data"),
                    f"Active element {el['symbol']} must have structural_characterization_summary.has_structural_data=True",
                )
                self.assertEqual(sro_sum.get("systems_with_sro_mro_count"), el["occurrence_count"])
                self.assertEqual(
                    sro_sum.get("direct_experimental_benchmark_count", 0)
                    + sro_sum.get("composition_weighted_reconstruction_count", 0),
                    el["occurrence_count"],
                )
                for vs in el["verified_systems"]:
                    v_doi = vs["reference_doi"].strip().lower()
                    self.assertIn(v_doi, registry_by_doi)
                    self.assertTrue(vs.get("paper_title"))
                    self.assertIn("structural_characterization", vs)
                    self.assertIn("provenance", vs["structural_characterization"])
                # Verify co-occurrences include all partners and shared_systems
                self.assertEqual(len(el["top_cooccurring_partners"]), el["partner_diversity"])
                for p_entry in el["top_cooccurring_partners"]:
                    self.assertIn("shared_systems", p_entry)
                    self.assertEqual(
                        len(p_entry["shared_systems"]),
                        p_entry["cooccurrence_count"],
                        f"shared_systems length must equal cooccurrence_count for {el['symbol']}-{p_entry['partner']}",
                    )
                for c_entry in el["top_correlations"]:
                    self.assertIn("shared_systems", c_entry)
                    self.assertEqual(
                        len(c_entry["shared_systems"]),
                        c_entry["co_occurrences"],
                        f"shared_systems length must equal co_occurrences for {el['symbol']}-{c_entry['partner']}",
                    )

        # 6. Verify interactive index.html contains the Amorphous Physics Guide Modal, Tab 5 SRO/MRO SVG plots, and provenance CSS classes
        html_text = (ROOT / "index.html").read_text(encoding="utf-8")
        self.assertIn("modalGuide", html_text)
        self.assertIn("openGuideModal", html_text)
        self.assertIn("pane-structure", html_text)
        self.assertIn("renderElementStructurePlots", html_text)
        self.assertIn("inspectSystemStructure", html_text)
        for css_cls in (
            ".sro-plot-card",
            ".sro-badge",
            ".sro-caption",
            ".partial-table",
            ".sro-svg",
            ".ring-bar-lbl",
            ".ring-bar-val",
            ".cooc-sys-list",
            ".cooc-sys-pill",
            ".prov-badge",
            ".prov-exp",
            ".prov-recon",
            ".prov-banner",
        ):
            self.assertIn(css_cls, html_text, f"Missing CSS rule {css_cls} in index.html")
        self.assertNotIn("201 Verified Inorganic", html_text)
        self.assertNotIn("S = 0–79", html_text)

    def test_step8_second_audit_remediations(self) -> None:
        """Verify all 7 remediation steps from the second ground-up audit."""
        from src.step2_parse_normalize import classify_synthesis_regime
        from src.structural_characterization_data import (
            DIRECT_EXPERIMENTAL_SRO_BENCHMARKS,
            _parse_cn_from_coord_map,
        )

        systems_payload = json.loads((ROOT / "amorphous_systems.json").read_text(encoding="utf-8"))
        systems = systems_payload["systems"]
        sys_by_formula = {s["formula"]: s for s in systems}
        sys_by_raw = {s["raw_formula"]: s for s in systems}

        # Step 1: Verify the 21 remediated DOIs match their exact compositions/papers
        expected_remediated_dois = {
            "BaSi2O5": "10.1016/j.jnoncrysol.2022.121477",
            "KAlSi3O8": "10.1016/0016-7037(79)90047-4",
            "Na2Mo2P2O12": "10.1016/s0167-577x(01)00245-2",
            "CoSiO3": "10.1039/c5sc02525g",
            "Ge2Sb2Se5": "10.1155/2018/7158079",
            "Ge20In10Se70": "10.1023/b:jmsc.0000041720.47875.88",
            "Fe40Ni40P14B6": "10.1007/bf00551801",
            "Fe76Si9B10P5": "10.2320/matertrans.mrp2007198",
            "Ce70Al10Cu20": "10.1016/j.actamat.2006.02.044",
            "Al86Ni8Ce6": "10.1143/jjap.27.l1796",
            "Hf50Cu30Ni10Al10": "10.2320/matertrans.43.2357",
            "Fe50Cr16Mo14P13C7": "10.1016/0010-938x(92)90147-u",
            "Cs2O-3B2O3": "10.1016/0022-3093(89)90425-0",
            "Ir45Ta55": "10.1557/jmr.1986.0758",
            "14Li2S-5P2S5-GeS2": "10.1016/j.jnoncrysol.2010.05.016",
            "Ge20Sb5Se75": "10.1016/j.ceramint.2023.12.189",
            "Ag5In5Sb60Te30": "10.1063/1.2184428",
            "GeSe3": "10.3389/fmats.2019.00133",
            "ZrO2": "10.1063/1.1319167",
            "Pd40Cu30Ni10P20": "10.2320/matertrans1989.37.181",
            "MoS2": "10.1002/cssc.201901811",
        }
        for raw_f, exp_doi in expected_remediated_dois.items():
            self.assertTrue(raw_f in sys_by_raw, f"Raw formula {raw_f} must exist in amorphous_systems.json")
            self.assertEqual(
                sys_by_raw[raw_f]["reference_doi"].lower(),
                exp_doi.lower(),
                f"Expected DOI {exp_doi} for {raw_f}, got {sys_by_raw[raw_f]['reference_doi']}",
            )

        # Step 2: Verify 100% of DIRECT_EXPERIMENTAL_SRO_BENCHMARKS keys match a system in amorphous_systems.json
        for bench_key in DIRECT_EXPERIMENTAL_SRO_BENCHMARKS:
            matched = (bench_key in sys_by_formula) or (bench_key in sys_by_raw)
            self.assertTrue(
                matched,
                f"Benchmark key {bench_key} in DIRECT_EXPERIMENTAL_SRO_BENCHMARKS must match a system in amorphous_systems.json",
            )
        exp_benchmarks = [
            s for s in systems
            if s["structural_characterization"]["provenance"]["is_direct_experimental_benchmark"]
        ]
        self.assertEqual(len(exp_benchmarks), 50, "All 50 experimental SRO/MRO benchmarks must match")
        self.assertTrue(
            sys_by_formula["Pd40Ni10Cu30P20"]["structural_characterization"]["provenance"]["is_direct_experimental_benchmark"]
        )
        self.assertTrue(
            sys_by_formula["Pd42.5Ni7.5Cu30P20"]["structural_characterization"]["provenance"]["is_direct_experimental_benchmark"]
        )
        self.assertTrue(
            sys_by_formula["Zr50Cu50"]["structural_characterization"]["provenance"]["is_direct_experimental_benchmark"]
        )

        # Step 3: Verify synthesis regime classifier does not match 'mm' inside 'Commercial'
        self.assertEqual(
            classify_synthesis_regime(
                "Fe40Ni40P14B6",
                "Fe40Ni40B6P14",
                "Metallic Glass",
                "Diffuse XRD halo; TEM SAED; DSC Tg=668 K (Metglas 2826)",
                "Commercial Metglas 2826 ribbon where 20 at.% (P+B) metalloids vitrify Fe-Ni Permalloy.",
            )[0],
            "rapid_quenched_ribbon",
        )
        self.assertEqual(sys_by_raw["Fe40Ni40P14B6"]["synthesis_regime"], "rapid_quenched_ribbon")
        self.assertEqual(sys_by_raw["Fe48Cr15Mo14C15B6Y2"]["synthesis_regime"], "bulk_melt_quenched")

        # Step 4: Verify index.html dynamically injects exact synthesis regime and benchmark counts
        pt_payload = json.loads((ROOT / "data" / "amorphous_periodic_table_118.json").read_text(encoding="utf-8"))
        reg_counts = {
            item["synthesis_regime"]: int(item["cnt"])
            for item in pt_payload["metadata"]["synthesis_regime_summary"]
        }
        bench_count = sum(
            1
            for sc in pt_payload["systems_sro_by_formula"].values()
            if isinstance(sc, dict)
            and (sc.get("provenance") or {}).get("overall_type") == "direct_experimental_benchmark"
        )
        html_text = (ROOT / "index.html").read_text(encoding="utf-8")
        for expected_sub in (
            f"Bulk Melt-Quenched ({reg_counts['bulk_melt_quenched']})",
            f"Rapid-Quenched Ribbon ({reg_counts['rapid_quenched_ribbon']})",
            f"Vapor / Thin-Film ({reg_counts['vapor_thin_film']})",
            f"Solid-State / Chemical ({reg_counts['chemical_solid_state']})",
            f"Lit. Benchmark Peak Anchors + Fourier-Consistent Curves ({bench_count} Canonical Systems)",
        ):
            self.assertTrue(expected_sub in html_text, f"Expected '{expected_sub}' in index.html")
        for forbidden_sub in (
            "Bulk Melt-Quenched (151)",
            "Rapid-Quenched Ribbon (48)",
            "Vapor / Thin-Film (42)",
            "Lit. Benchmark Peak Anchors + Parameterized Curve (36 Canonical Systems)",
        ):
            self.assertFalse(forbidden_sub in html_text, f"Did not expect '{forbidden_sub}' in index.html")

        # Step 5: Verify _parse_cn_from_coord_map and heavy-metal fluoride / halide coordination numbers
        self.assertEqual(_parse_cn_from_coord_map("Zr", {"Zr": "ZrF7/ZrF8 polyhedra (CN=7-8)"}, 4.0), 7.5)
        self.assertEqual(_parse_cn_from_coord_map("Th", {"Th": "ThF8/ThF9 polyhedra (CN=8-9)"}, 6.0), 8.5)
        self.assertEqual(
            _parse_cn_from_coord_map(
                "Al",
                {"Al": "Tetrahedral AlO4 (CN=4, ~55%), pentahedral AlO5 (CN=5, ~35%), octahedral AlO6 (CN=6, ~10%)"},
                4.0,
            ),
            4.5,
        )
        zblan_pairs = {
            p["pair"]: p["cn_ij"]
            for p in sys_by_raw["Zr0.53Ba0.20La0.04Al0.03Na0.20F2.93"]["structural_characterization"]["rdf_gr"]["partial_pairs"]
        }
        self.assertEqual(zblan_pairs["Zr–F"], 7.5)
        self.assertEqual(zblan_pairs["Ba–F"], 9.0)
        self.assertEqual(zblan_pairs["Al–F"], 6.0)

        znbr2_pairs = {
            p["pair"]: p["cn_ij"]
            for p in sys_by_raw["ZnBr2"]["structural_characterization"]["rdf_gr"]["partial_pairs"]
        }
        self.assertEqual(znbr2_pairs["Zn–Br"], 4.0)

        # Step 6: Verify honest ring/Voronoi provenance badges and literature Voronoi bars
        allowed_topo_badges = {
            "🔬 Published RMC / AIMD Literature Ring / Voronoi Benchmark",
            "⚖️ Archetype-Guided Composition-Weighted Topology",
            "⚖️ Composition-Weighted Topological Reconstruction",
        }
        for s in systems:
            topo_sec = s["structural_characterization"]["ring_or_voronoi_distribution"]
            self.assertIn(topo_sec["source_badge"], allowed_topo_badges)
            self.assertNotEqual(topo_sec["source_badge"], "🔬 Literature RMC / AIMD Topology Benchmark")
        for bmg_f in ("Zr50Cu50", "Zr36Cu64", "Ni80P20", "Fe80B20"):
            self.assertEqual(
                sys_by_formula[bmg_f]["structural_characterization"]["ring_or_voronoi_distribution"]["source_badge"],
                "🔬 Published RMC / AIMD Literature Ring / Voronoi Benchmark",
            )

        # Step 7: Verify specific metallic glass sub-categories are preserved in statistical_analysis_results.json
        stats_data = json.loads((ROOT / "data" / "statistical_analysis_results.json").read_text(encoding="utf-8"))
        el_cat_by_sym = {
            e["element_symbol"]: e["structural_category"]
            for e in stats_data["element_statistics_by_frequency"]
        }
        self.assertEqual(el_cat_by_sym["Cu"], "Intermediate (Metallic Icosahedral Cluster Former)")
        self.assertEqual(el_cat_by_sym["Ni"], "Intermediate (Metallic Cluster Former)")
        self.assertEqual(el_cat_by_sym["Pd"], "Intermediate (Metallic Glass Host)")
        self.assertEqual(el_cat_by_sym["Cr"], "Intermediate (Metallic Passivator)")
        self.assertIn("metallic_glass_subcategories", stats_data["tetrahedral_sub_analysis"])

    def test_step9_third_audit_remediations(self) -> None:
        from src.amorphous_advantage_data import AMORPHOUS_VS_CRYSTALLINE_BENCHMARKS
        from src.catalog_oxides_chalcogenides import OXIDE_AND_CHALCOGENIDE_SYSTEMS
        from src.catalog_metals_covalent import METALS_COVALENT_AND_CONTROL_SYSTEMS
        from src.catalog_extended_systems import EXTENDED_AMORPHOUS_SYSTEMS
        from src.step2_parse_normalize import parse_molar_counts
        from src.step5_generate_report import CRYSTALLINE_TO_AMORPHOUS_CONVERSION_EXAMPLES
        from src.structural_characterization_data import compute_system_structural_characterization

        systems_payload = json.loads((ROOT / "amorphous_systems.json").read_text(encoding="utf-8"))
        systems = systems_payload["systems"]
        sys_by_raw = {s["raw_formula"]: s for s in systems}

        # 1. Verify multi-anion and mixed-network systems have zero unphysical anion-anion pairs
        forbidden_anion_pairs = {"I–O", "O–I", "I–Te", "Te–I", "I–Se", "Se–I", "C–O", "O–C", "N–O", "O–N"}
        for s in systems:
            pairs = {p["pair"] for p in s["structural_characterization"]["rdf_gr"]["partial_pairs"]}
            overlap = pairs & forbidden_anion_pairs
            self.assertFalse(
                overlap,
                f"System {s['raw_formula']} ({s['formula']}) contains unphysical anion-anion pairs: {overlap}",
            )

        expected_secondary_pairs = {
            "AgI-AgPO3": {"Ag–I", "P–O", "Ag–O"},
            "CuI-Cu2O-MoO3": {"Cu–I", "Mo–O", "Cu–O"},
            "Te73Ge20I7": {"Ge–I", "Ge–Te"},
            "SiOC0.4": {"Si–O", "Si–C"},
            "Ca0.02SiC0.25O1.52": {"Si–O", "Si–C", "Ca–O"},
            "Y0.12Al0.22Si0.66O1.29N0.36": {"Si–O", "Si–N", "Al–O", "Al–N", "Y–O", "Y–N"},
            "SiBN3C": {"Si–N", "Si–C", "B–N", "C–N"},
            "BC2N": {"B–N", "B–C", "C–N"},
        }
        for raw_f, req_pairs in expected_secondary_pairs.items():
            actual_pairs = {
                p["pair"] for p in sys_by_raw[raw_f]["structural_characterization"]["rdf_gr"]["partial_pairs"]
            }
            self.assertTrue(
                req_pairs.issubset(actual_pairs),
                f"System {raw_f} missing expected pairs {req_pairs - actual_pairs} (got {actual_pairs})",
            )

        # Also unit-test multi-cation halochalcogenide GeAsSeI directly
        geassei_sc = compute_system_structural_characterization(
            "GeAsSeI", "GeAsSeI", "Chalcogenide", atomic_fractions={"Ge": 0.25, "As": 0.25, "Se": 0.25, "I": 0.25}
        )
        geassei_pairs = {p["pair"] for p in geassei_sc["rdf_gr"]["partial_pairs"]}
        self.assertTrue({"Ge–I", "As–I", "Ge–Se", "As–Se"}.issubset(geassei_pairs))
        self.assertFalse(geassei_pairs & forbidden_anion_pairs)

        # 2. Verify all 17 remediated catalog citations and 100% DOI registry synchronization
        expected_remediated_dois = {
            "Te4V2O13": "10.1016/j.molstruc.2008.02.009",
            "BaTi2O5": "10.1021/acs.jpcc.6b08248",
            "GeS2": "10.1016/s0022-3093(01)00667-6",
            "GeAsSe3": "10.1103/physrevb.66.134204",
            "Te73Ge20I7": "10.1088/0953-8984/22/40/404207",
            "Fe78Si9B13": "10.1007/bf00445998",
            "Zr55Cu30Al10Ni5": "10.2320/matertrans1989.37.185",
            "Ti40Zr25Ni8Cu9Be18": "10.1016/j.jnoncrysol.2015.10.018",
            "Ti50Cu25Ni15Sn5Be5": "10.1007/978-3-662-64978-7_66",
            "Fe50Cr16Mo14P13C7": "10.1016/0010-938x(92)90147-u",
            "Ca32Mg12Zn38Yb18": "10.1016/j.jnoncrysol.2018.02.028",
            "AlN": "10.1016/j.tsf.2011.09.079",
            "Ca0.02SiC0.25O1.52": "10.3390/ma17246159",
            "Cs2O-3B2O3": "10.1016/0022-3093(89)90425-0",
            "BaO-4B2O3": "10.1007/s12633-016-9492-y",
            "14Li2S-5P2S5-GeS2": "10.1016/j.jnoncrysol.2010.05.016",
            "(Zr0.55Cu0.30Al0.10Ni0.05)99Nb1": "10.1016/j.msea.2015.11.063",
        }
        for raw_f, exp_doi in expected_remediated_dois.items():
            self.assertEqual(sys_by_raw[raw_f]["reference_doi"].lower(), exp_doi.lower())

        import re
        from src.structural_characterization_data import DIRECT_EXPERIMENTAL_SRO_BENCHMARKS

        sro_doi_re = re.compile(r"10\.\d{4,9}/[^\s\],;\"'<>]+")
        all_catalog_entries = (
            list(OXIDE_AND_CHALCOGENIDE_SYSTEMS)
            + list(METALS_COVALENT_AND_CONTROL_SYSTEMS)
            + list(EXTENDED_AMORPHOUS_SYSTEMS)
        )
        active_dois = (
            {e[3].strip().lower() for e in all_catalog_entries}
            | {
                e[7]["foundational_theory_doi"].strip().lower()
                for e in all_catalog_entries
                if len(e) >= 8 and isinstance(e[7], dict) and e[7].get("foundational_theory_doi")
            }
            | {ex["doi"].strip().lower() for ex in CRYSTALLINE_TO_AMORPHOUS_CONVERSION_EXAMPLES}
            | {b["reference_doi"].strip().lower() for b in AMORPHOUS_VS_CRYSTALLINE_BENCHMARKS}
            | {
                d.rstrip(".,;]").lower()
                for b in DIRECT_EXPERIMENTAL_SRO_BENCHMARKS.values()
                for d in sro_doi_re.findall(str(b.get("ref", "")))
            }
        )
        reg_payload = json.loads((ROOT / "data" / "verified_doi_registry.json").read_text(encoding="utf-8"))
        reg_dois = {k.lower() for k in reg_payload["verified_dois"].keys()}
        self.assertEqual(active_dois, reg_dois, "verified_doi_registry.json keys must match active catalog DOIs with 0 missing and 0 orphaned")

        # 3. Verify dynamic Silicon occurrence count in index.html and template tokens in build_interactive_table.py
        builder_src = (ROOT / "build_interactive_table.py").read_text(encoding="utf-8")
        self.assertIn("__SI_COUNT__", builder_src)
        self.assertNotIn("|| 241", builder_src)

        html_text = (ROOT / "index.html").read_text(encoding="utf-8")
        self.assertTrue("CN=4 &middot; N=66" in html_text, "Expected CN=4 &middot; N=66 in index.html")
        self.assertTrue("2. Verified Systems (66)" in html_text, "Expected 2. Verified Systems (66) in index.html")
        self.assertFalse("CN=4 &middot; N=65" in html_text, "Unexpected stale CN=4 &middot; N=65 in index.html")
        self.assertFalse("2. Verified Systems (65)" in html_text, "Unexpected stale 2. Verified Systems (65) in index.html")

        # 4. Verify WO3-4TeO2 stoichiometry and molar-ratio docstring
        self.assertIn("WO3-4TeO2", sys_by_raw)
        self.assertNotIn("WO3-TeO2", sys_by_raw)
        self.assertEqual(sys_by_raw["WO3-4TeO2"]["formula"], "WTe4O11")
        self.assertIn("molar ratios", parse_molar_counts.__doc__ or "")

    def test_step10_fourth_audit_remediations(self) -> None:
        """Verify all 5 remediation steps from the fourth ground-up audit."""
        systems_payload = json.loads((ROOT / "amorphous_systems.json").read_text(encoding="utf-8"))
        systems = systems_payload["systems"]
        sys_by_raw = {s["formula"]: s for s in systems}
        sys_by_raw.update({s["raw_formula"]: s for s in systems})

        # Step 1: Verify SiH0.12 (a-Si:H) includes Si-Si (2.35 A) + Si-H (1.48 A) and Si0.5Ge0.5 includes Si-Ge, Si-Si, Ge-Ge
        sih_gr = sys_by_raw["SiH0.12"]["structural_characterization"]["rdf_gr"]
        sih_pairs = {p["pair"]: p["r_ij_A"] for p in sih_gr["partial_pairs"]}
        self.assertIn("Si–Si", sih_pairs)
        self.assertIn("Si–H", sih_pairs)
        self.assertEqual(sih_pairs["Si–Si"], 2.35)
        self.assertEqual(sih_pairs["Si–H"], 1.48)
        self.assertEqual(sih_gr["r1_A"], 2.35)

        sige_gr = sys_by_raw["Si0.5Ge0.5"]["structural_characterization"]["rdf_gr"]
        sige_pairs = {p["pair"]: p["r_ij_A"] for p in sige_gr["partial_pairs"]}
        self.assertEqual(set(sige_pairs.keys()), {"Si–Ge", "Si–Si", "Ge–Ge"})
        self.assertEqual(sige_pairs["Si–Ge"], 2.38)
        self.assertEqual(sige_pairs["Si–Si"], 2.35)
        self.assertEqual(sige_pairs["Ge–Ge"], 2.45)

        # Step 2: Verify first_shell_cn in modified oxides/oxynitrides/halides reports network-former CN (<= 7.5), not modifier cage CN
        for raw_f, max_cn in (
            ("Cs2O-3B2O3", 4.0),
            ("BaSi2O5", 4.0),
            ("KAlSi3O8", 4.0),
            ("Na2Si2O5", 4.0),
            ("Y0.12Al0.22Si0.66O1.29N0.36", 4.5),
            ("Al0.35Ca0.25Sr0.15Ba0.15Mg0.10F2.35", 6.0),
        ):
            gr_sec = sys_by_raw[raw_f]["structural_characterization"]["rdf_gr"]
            self.assertLessEqual(
                gr_sec["first_shell_cn"],
                max_cn,
                f"Expected network-former first_shell_cn <= {max_cn} for {raw_f}, got {gr_sec['first_shell_cn']}",
            )
            first_pair = gr_sec["partial_pairs"][0]["pair"]
            self.assertFalse(
                first_pair.startswith(("Cs–", "Ba–", "K–", "Na–", "Y–")),
                f"First partial pair of {raw_f} must be a network-former pair, got {first_pair}",
            )

        # Step 3: Verify Covalent Network bond angles and ring/polyhedral topologies differentiate halide, B12, pnictogen, sp2 BN, and nitride subclasses
        baalf_sc = sys_by_raw["Al0.35Ca0.25Sr0.15Ba0.15Mg0.10F2.35"]["structural_characterization"]
        self.assertAlmostEqual(baalf_sc["bond_angle_distribution"]["intra_polyhedral_angle_deg"], 90.0, delta=2.0)
        self.assertIn("MF6–MF8", baalf_sc["ring_or_voronoi_distribution"]["dominant_motif"])
        self.assertIn("Fluoroaluminate", baalf_sc["ring_or_voronoi_distribution"]["topology_type"])

        b_sc = sys_by_raw["B"]["structural_characterization"]
        self.assertAlmostEqual(b_sc["bond_angle_distribution"]["intra_polyhedral_angle_deg"], 60.0, delta=2.0)
        self.assertIn("B12", b_sc["ring_or_voronoi_distribution"]["dominant_motif"])

        for pnic in ("P", "Sb"):
            p_sc = sys_by_raw[pnic]["structural_characterization"]
            self.assertLess(p_sc["bond_angle_distribution"]["intra_polyhedral_angle_deg"], 103.0)
            self.assertIn("Pyramidal", p_sc["ring_or_voronoi_distribution"]["dominant_motif"])

        for sp2_f in ("BN", "BC2N"):
            sp2_sc = sys_by_raw[sp2_f]["structural_characterization"]
            self.assertGreaterEqual(sp2_sc["bond_angle_distribution"]["intra_polyhedral_angle_deg"], 114.0)
            self.assertIn("sp2", sp2_sc["ring_or_voronoi_distribution"]["topology_type"])
            self.assertIn("Borazine", sp2_sc["ring_or_voronoi_distribution"]["dominant_motif"])

        # Step 4: Verify modified thio-chalcogenides report covalent network-former r1_A and order network-former pairs first
        expected_chalc_r1 = {
            "Li3PS4": (2.04, "P–S"),
            "Na3PS4": (2.04, "P–S"),
            "Li7P3S11": (2.04, "P–S"),
            "14Li2S-5P2S5-GeS2": (2.06, "P–S"),
            "Na2S-GeS2": (2.22, "Ge–S"),
            "Li2B2S4": (1.86, "B–S"),
            "3Li2S-B2S3": (1.86, "B–S"),
            "AgAsS2": (2.26, "As–S"),
            "Cu0.20(GeSe2)0.80": (2.36, "Ge–Se"),
            "Tl2Se-As2Se3": (2.41, "As–Se"),
        }
        for raw_f, (exp_r1, exp_first_pair) in expected_chalc_r1.items():
            gr_sec = sys_by_raw[raw_f]["structural_characterization"]["rdf_gr"]
            self.assertAlmostEqual(
                gr_sec["r1_A"],
                exp_r1,
                delta=0.03,
                msg=f"Expected r1_A ~ {exp_r1} A for {raw_f}, got {gr_sec['r1_A']}",
            )
            self.assertEqual(
                gr_sec["partial_pairs"][0]["pair"],
                exp_first_pair,
                f"Expected first pair {exp_first_pair} for {raw_f}, got {gr_sec['partial_pairs'][0]['pair']}",
            )
            self.assertLessEqual(gr_sec["first_shell_cn"], 4.0)

        # Step 5: Verify build_interactive_table.py uses dynamic role/category tokens and CLAUDE.md documents 6 steps
        builder_src = (ROOT / "build_interactive_table.py").read_text(encoding="utf-8")
        for token in (
            "__COUNT_FULL__",
            "__COUNT_HALF__",
            "__COUNT_NONE__",
            "__COUNT_ACTIVE__",
            "__COUNT_TET__",
            "__COUNT_CAT_1A__",
            "__COUNT_CAT_1B__",
            "__COUNT_CAT_2A__",
            "__COUNT_CAT_2B__",
            "__COUNT_CAT_2C__",
        ):
            self.assertIn(token, builder_src, f"Expected dynamic token {token} in build_interactive_table.py")
        claude_md = (ROOT / "CLAUDE.md").read_text(encoding="utf-8")
        self.assertIn("Step 6", claude_md)
        self.assertIn("structural_characterization_data.py", claude_md)

    def test_step11_vpn_fulltext_sro_mro_extraction(self) -> None:
        """Verify full-text VPN paper extraction artifacts and audited direct experimental SRO/MRO benchmarks."""
        vpn_summary_path = ROOT / "data" / "vpn_extracted_sro_mro.json"
        vpn_tables_path = ROOT / "data" / "vpn_extracted_structural_tables.json"
        self.assertTrue(vpn_summary_path.exists(), "data/vpn_extracted_sro_mro.json must exist")
        self.assertTrue(vpn_tables_path.exists(), "data/vpn_extracted_structural_tables.json must exist")

        vpn_summary = json.loads(vpn_summary_path.read_text(encoding="utf-8"))
        meta = vpn_summary["metadata"]
        self.assertEqual(meta["pdf_files_downloaded"], 72)
        self.assertEqual(meta["pdf_files_with_extractable_text"], 61)
        self.assertEqual(meta["scanned_image_pdfs_without_ocr"], 11)
        self.assertEqual(meta["elsevier_xml_metadata_stubs"], 72)
        self.assertEqual(meta["fulltext_files_downloaded"], 61)

        systems_payload = json.loads((ROOT / "amorphous_systems.json").read_text(encoding="utf-8"))
        sys_by_formula = {s["formula"]: s for s in systems_payload["systems"]}
        sys_by_raw = {s["raw_formula"]: s for s in systems_payload["systems"]}

        expected_replaced_catalog_dois = {
            "As2O3": "10.1016/0022-3093(89)90274-3",
            "LaAl3Si3O12": "10.1016/j.jnoncrysol.2010.01.017",
            "BaB4O7": "10.1063/5.0153282",
            "CaGa2O4": "10.1016/s0022-3093(87)80110-2",
            "LaTaB4O10": "10.1016/j.jallcom.2025.178622",
            "MnSiO3": "10.1016/j.jallcom.2019.07.012",
            "CdP2O6": "10.1016/s0022-3093(01)01049-3",
            "Al2O3-3P2O5": "10.1007/bf01197650",
        }
        for raw_f, exp_doi in expected_replaced_catalog_dois.items():
            self.assertEqual(sys_by_raw[raw_f]["reference_doi"].lower(), exp_doi.lower())

        expected_vpn_benchmarks = {
            "Al2O3": (2.11, 1.80, 2.90, "10.3389/fmats.2019.00038"),
            "Ta2O5": (2.04, 1.97, 3.74, "10.1063/1.4913586"),
            "As2S3": (1.24, 2.28, 3.52, "10.1103/physrevb.39.10342"),
            "As2Se3": (1.22, 2.42, 3.68, "10.1016/j.jnoncrysol.2005.11.054"),
            "GeSe3": (1.06, 2.37, 3.85, "10.3389/fmats.2019.00133"),
            "GaN": (2.18, 1.95, 3.18, "10.1103/physrevlett.79.677"),
            "MoGe": (2.78, 2.65, 4.45, "10.1103/physrevb.37.2979"),
            "Zr50Cu40Al10": (2.71, 2.86, 4.78, "10.2320/matertrans.mbw200833"),
        }
        for formula, (exp_q1, exp_r1, exp_r2, exp_doi) in expected_vpn_benchmarks.items():
            self.assertIn(formula, sys_by_formula)
            sc = sys_by_formula[formula]["structural_characterization"]
            self.assertTrue(sc["provenance"]["is_direct_experimental_benchmark"])
            self.assertEqual(sc["diffraction_sq"]["q1_inv_A"], exp_q1)
            self.assertEqual(sc["rdf_gr"]["r1_A"], exp_r1)
            self.assertEqual(sc["rdf_gr"]["r2_A"], exp_r2)
            self.assertIn(exp_doi, sc["provenance"]["benchmark_reference"])

        # Ensure EXAFS/TEM-RDF-only papers (BN, GeAsSe3, GeSi) and non-diffraction papers (As2O3, BaB4O7)
        # are NOT falsely flagged as full diffraction+RDF+angle experimental benchmarks
        for non_full_bench in ("BN", "GeAsSe3", "GeSi", "As2O3", "BaB4O7"):
            sc = sys_by_formula[non_full_bench]["structural_characterization"]
            self.assertFalse(
                sc["provenance"]["is_direct_experimental_benchmark"],
                f"{non_full_bench} must not be marked as a full diffraction/RDF/angle benchmark",
            )
            self.assertEqual(sc["diffraction_sq"]["source_type"], "composition_weighted_reconstruction")
        # Verify GaN does not claim an experimental ring percentage breakdown
        self.assertEqual(
            sys_by_formula["GaN"]["structural_characterization"]["ring_or_voronoi_distribution"]["source_type"],
            "composition_weighted_reconstruction",
        )

    def test_step12_scientific_remediation_and_progressive_ui(self) -> None:
        import re
        from src.step2_parse_normalize import ELECTROPOSITIVE_MODIFIER_CATIONS
        from src.step5_generate_report import CRYSTALLINE_TO_AMORPHOUS_CONVERSION_EXAMPLES

        systems_payload = json.loads((ROOT / "amorphous_systems.json").read_text(encoding="utf-8"))
        systems = systems_payload["systems"]
        self.assertEqual(len(systems), 247)
        by_key = {s["raw_formula"]: s for s in systems} | {s["formula"]: s for s in systems}

        pt_payload = json.loads((ROOT / "data" / "amorphous_periodic_table_118.json").read_text(encoding="utf-8"))
        el_by_sym = {e["symbol"]: e for e in pt_payload["elements"]}

        # 1. 100% Literature, Title & Tier-1/2/3 Alignment
        html_tag_re = re.compile(r"</?(?:sub|sup)>", re.IGNORECASE)
        for s in systems:
            title = s.get("paper_title") or ""
            src_ref = s.get("source_reference") or ""
            self.assertFalse(
                html_tag_re.search(title),
                f"System {s['raw_formula']} paper_title still contains HTML sub/sup tags: {title}",
            )
            self.assertFalse(
                html_tag_re.search(src_ref),
                f"System {s['raw_formula']} source_reference still contains HTML sub/sup tags: {src_ref}",
            )

        tier1_two_tier_dois = {
            "SiO2": ("10.1107/s0021889869006868", "10.1021/ja01349a006"),
            "BeF2": ("10.1016/0022-3093(72)90286-4", "10.1063/1.439719"),
            "As": ("10.1080/14786437608221112", "10.1080/14786437408226604"),
            "GaN": ("10.1016/s0169-4332(96)00872-0", "10.1103/physrevlett.79.677"),
        }
        for key, (exp_doi, theory_doi) in tier1_two_tier_dois.items():
            s = by_key[key]
            self.assertEqual((s.get("reference_doi") or "").lower(), exp_doi.lower())
            self.assertEqual((s.get("foundational_theory_doi") or "").lower(), theory_doi.lower())

        tier_single_dois = {
            "B2O3": "10.1016/0022-3093(82)90092-8",
            "CaSiO3": "10.1038/335525a0",
            "Co80B20": "10.1515/zna-1981-0209",
            "MnSi": "10.1103/physrevb.20.3391",
            "Ru75B25": "10.1016/j.tsf.2016.12.016",
            "Ir45Ta55": "10.1557/jmr.1986.0758",
        }
        for key, exp_doi in tier_single_dois.items():
            self.assertEqual((by_key[key].get("reference_doi") or "").lower(), exp_doi.lower())

        ex9 = CRYSTALLINE_TO_AMORPHOUS_CONVERSION_EXAMPLES[8]
        self.assertIn("P2O5-2MoO3", ex9["amorphous_system"])
        self.assertEqual(ex9["doi"].strip().lower(), "10.1016/s0022-3093(97)00023-9")

        # 2. 78 Active Elements, Halide Class & chemical_solid_state Regime
        hg = el_by_sym["Hg"]
        self.assertEqual(hg["atomic_number"], 80)
        self.assertTrue(hg["in_amorphous_dataset"])
        self.assertEqual(hg["fill_mode"], "full")
        self.assertEqual(hg["category_code"], "oxide_chalcogenide_intermediate")

        halide_keys = (
            "BeF2",
            "ZnCl2",
            "ZnBr2",
            "Zr0.53Ba0.20La0.04Al0.03Na0.20F2.93",
            "Al0.35Ca0.25Sr0.15Ba0.15Mg0.10F2.35",
            "BaYbThZnF11",
        )
        for hk in halide_keys:
            self.assertEqual(by_key[hk]["material_class"], "Halide", f"{hk} must be Halide")
        self.assertEqual(by_key["Ca0.02SiC0.25O1.52"]["material_class"], "Covalent Network")

        chem_keys = (
            "MnSiO3",
            "CoSiO3",
            "Li3PS4",
            "Na3PS4",
            "SiBN3C",
            "SiOC0.4",
            "P",
            "Ca0.02SiC0.25O1.52",
            "Li7P3S11",
            "14Li2S-5P2S5-GeS2",
            "Mn26Al74",
            "In2O3",
            "MoS3",
            "MoS2",
            "H2O",
        )
        for ck in chem_keys:
            self.assertEqual(
                by_key[ck]["synthesis_regime"],
                "chemical_solid_state",
                f"{ck} must have chemical_solid_state regime",
            )
        self.assertEqual(by_key["V45Zr55"]["synthesis_regime"], "vapor_thin_film")
        self.assertEqual(by_key["Ir45Ta55"]["synthesis_regime"], "rapid_quenched_ribbon")

        # 3. Metallic Glass Peak Terminology (Principal Diffraction Peak vs. FSDP)
        mg_systems = [s for s in systems if s["material_class"] == "Metallic Glass"]
        self.assertGreater(len(mg_systems), 50)
        for s in mg_systems:
            sc = s["structural_characterization"]
            sq = sc["diffraction_sq"]
            self.assertFalse(sq["has_fsdp"], f"Metallic Glass {s['formula']} must have has_fsdp=False")
            self.assertEqual(sq["peak1_type"], "Principal Peak")
            self.assertEqual(sq["peak1_label"], "Principal Diffraction Peak (PP)")
            self.assertNotIn("First Sharp Diffraction Peak", json.dumps(sc))

        # 4. Faber-Ziman X-Ray vs. Neutron Weights & Fourier-Consistent Positive S(Q) / Keen Cross-Section
        from src.structural_characterization_data import NEUTRON_COH_B_FM

        for s in systems:
            sc = s["structural_characterization"]
            sq = sc["diffraction_sq"]
            gr = sc["rdf_gr"]
            is_null = bool(gr.get("is_neutron_null_matrix"))
            has_neg_b = is_null or any(NEUTRON_COH_B_FM.get(e["element_symbol"], 5.0) < 0 for e in s["elements"])
            b_bar = float(gr["mean_neutron_b_fm"])
            b_sq = sum(float(e["atomic_fraction"]) * (NEUTRON_COH_B_FM[e["element_symbol"]] ** 2) for e in s["elements"])
            al_b = (b_bar ** 2) / b_sq
            for probe_key in ("xray_curve_points", "neutron_curve_points"):
                pts = sq[probe_key]
                self.assertGreater(len(pts), 0, f"{s['formula']} missing {probe_key}")
                for pt in pts:
                    if probe_key == "xray_curve_points" or not has_neg_b:
                        self.assertGreaterEqual(pt[1], 0.035, f"{s['formula']} {probe_key} has S(Q) < 0.035 at Q={pt[0]}")
                    else:
                        icoh = pt[1] if is_null else (1.0 - al_b) + al_b * pt[1]
                        self.assertGreaterEqual(icoh, 0.035, f"{s['formula']} {probe_key} has Keen I_coh/<b^2> < 0.035 at Q={pt[0]}")

            pairs = gr["partial_pairs"]
            xr_sum = sum(float(p["xray_weight"]) for p in pairs)
            nt_sum = sum(abs(float(p["neutron_weight"])) for p in pairs)
            self.assertAlmostEqual(xr_sum, 1.0, delta=0.01, msg=f"{s['formula']} xray_weight sum={xr_sum}")
            self.assertAlmostEqual(nt_sum, 1.0, delta=0.01, msg=f"{s['formula']} |neutron_weight| sum={nt_sum}")

        for mc_key in ("Li3PS4", "Na2B4O7", "SiH0.12", "Zr50Cu40Al10"):
            sc = by_key[mc_key]["structural_characterization"]
            self.assertNotEqual(
                sc["rdf_gr"]["xray_curve_points"],
                sc["rdf_gr"]["neutron_curve_points"],
                f"{mc_key} g(r) X-ray and neutron curves must differ",
            )
            self.assertNotEqual(
                sc["diffraction_sq"]["xray_curve_points"],
                sc["diffraction_sq"]["neutron_curve_points"],
                f"{mc_key} S(Q) X-ray and neutron curves must differ",
            )

        # 5. BMG Large-Atom Cage Role & 3D Motif Fix
        for s in mg_systems:
            for el_entry in s["elements"]:
                sym = el_entry["element_symbol"]
                if sym in ELECTROPOSITIVE_MODIFIER_CATIONS:
                    self.assertEqual(
                        el_entry["element_role"],
                        "BMG Large-Atom Host / Topological Cage",
                        f"Electropositive host {sym} in MG {s['formula']} must have BMG Large-Atom Host / Topological Cage role",
                    )

        for lan in ("Ce", "Pr", "Gd", "Tb", "Dy", "Ho", "Tm", "Yb", "Lu"):
            self.assertEqual(
                el_by_sym[lan]["motif_3d"]["motif_id"],
                "bmg_large_atom_cage",
                f"Zero-oxide lanthanide {lan} must use bmg_large_atom_cage 3D motif",
            )
        for alk in ("Na", "K"):
            self.assertEqual(
                el_by_sym[alk]["motif_3d"]["motif_id"],
                "modifier_nbo_cage",
                f"Oxide modifier {alk} must retain modifier_nbo_cage 3D motif",
            )

        # 6. Unbiased Composite Amorphous Induction Score (S_i)
        for ch in ("S", "Se"):
            for weak in ("In", "W"):
                self.assertGreater(
                    el_by_sym[ch]["amorphous_induction_score"],
                    el_by_sym[weak]["amorphous_induction_score"],
                    f"{ch} S_i must strictly exceed {weak} S_i",
                )

        # 7. 3-View Progressive-Disclosure Interactive Suite (index.html)
        html_text = (ROOT / "index.html").read_text(encoding="utf-8")
        for expected_ui_token in (
            "view-ptable",
            "view-advantages",
            "view-calculator",
            ".ptable-scroll-wrap",
            "moreFiltersPanel",
            "bmg_large_atom_cage",
            "render2DSvgMotifFallback",
            "X-Ray",
            "Neutron",
            "probeBtnXray",
            "probeBtnNeutron",
            "sroExtraDetails",
            "exportCatalogCSV",
            "exportCatalogBibTeX",
        ):
            self.assertIn(expected_ui_token, html_text, f"Missing UI token '{expected_ui_token}' in index.html")

    def test_step13_post_scratch_audit_guarantees(self) -> None:
        """Enforce all four zero-trust post-scratch-audit verification gates."""
        import ast
        import re
        import subprocess
        from src.amorphous_advantage_data import AMORPHOUS_VS_CRYSTALLINE_BENCHMARKS
        from src.catalog_extended_systems import EXTENDED_AMORPHOUS_SYSTEMS
        from src.catalog_metals_covalent import METALS_COVALENT_AND_CONTROL_SYSTEMS
        from src.catalog_oxides_chalcogenides import OXIDE_AND_CHALCOGENIDE_SYSTEMS
        from src.step5_generate_report import CRYSTALLINE_TO_AMORPHOUS_CONVERSION_EXAMPLES
        import re
        from src.structural_characterization_data import DIRECT_EXPERIMENTAL_SRO_BENCHMARKS
        from src.verify_and_resolve_dois import check_topical_and_element_validity

        # ------------------------------------------------------------------
        # Gate 1: Zero Whitelist Bypasses, Citation Validity, Charge & Hygiene
        # ------------------------------------------------------------------
        verifier_src = (ROOT / "src" / "verify_and_resolve_dois.py").read_text(encoding="utf-8")
        self.assertNotIn("SEMINAL_FORMULA_DOIS", verifier_src)
        self.assertNotIn("CURATED_CANONICAL_DOIS", verifier_src)

        reg_payload = json.loads((ROOT / "data" / "verified_doi_registry.json").read_text(encoding="utf-8"))
        verified_dois = reg_payload["verified_dois"]
        self.assertEqual(len(verified_dois), 279)
        reg_by_doi = {k.lower(): v for k, v in verified_dois.items()}

        all_catalog_entries = (
            list(OXIDE_AND_CHALCOGENIDE_SYSTEMS)
            + list(METALS_COVALENT_AND_CONTROL_SYSTEMS)
            + list(EXTENDED_AMORPHOUS_SYSTEMS)
        )
        self.assertEqual(len(all_catalog_entries), 252)

        for entry in all_catalog_entries:
            raw_f, mat_cls, doi = entry[0], entry[1], entry[3].strip().lower()
            self.assertIn(doi, reg_by_doi, f"Missing registry entry for {raw_f} ({doi})")
            meta = dict(reg_by_doi[doi])
            meta["openalex_abstract"] = (meta.get("openalex") or {}).get("abstract") or ""
            ok, score, reason = check_topical_and_element_validity(meta, raw_f, mat_cls)
            self.assertTrue(
                ok,
                f"check_topical_and_element_validity failed for {raw_f} ({doi}): score={score}, reason={reason}",
            )

        doi_re = re.compile(r"10\.\d{4,9}/[^\s\],;\"'>]+", re.I)
        systems_payload = json.loads((ROOT / "amorphous_systems.json").read_text(encoding="utf-8"))
        systems = systems_payload["systems"]
        self.assertEqual(len(systems), 247)
        by_f = {s["formula"]: s for s in systems}
        by_raw = {s["raw_formula"]: s for s in systems}

        required_dois: set[str] = set()
        for bench in DIRECT_EXPERIMENTAL_SRO_BENCHMARKS.values():
            for d in doi_re.findall(bench.get("ref", "")):
                required_dois.add(d.rstrip(".").lower())
        for s in systems:
            bref = (s["structural_characterization"]["provenance"].get("benchmark_reference") or "")
            for d in doi_re.findall(bref):
                required_dois.add(d.rstrip(".").lower())
        for adv in AMORPHOUS_VS_CRYSTALLINE_BENCHMARKS:
            required_dois.add(adv["reference_doi"].strip().lower())
        for ex in CRYSTALLINE_TO_AMORPHOUS_CONVERSION_EXAMPLES:
            required_dois.add(ex["doi"].strip().lower())
        for entry in all_catalog_entries:
            if len(entry) >= 8 and isinstance(entry[7], dict) and entry[7].get("foundational_theory_doi"):
                required_dois.add(entry[7]["foundational_theory_doi"].strip().lower())

        for doi in sorted(required_dois):
            self.assertIn(doi, reg_by_doi, f"Required DOI {doi} missing from verified_doi_registry.json")
            self.assertEqual(reg_by_doi[doi].get("http_status"), 200, f"DOI {doi} must have http_status == 200")

        # Ionic charge neutrality on ZBLAN & all 6 Halide systems
        self.assertAlmostEqual(0.53 * 4 + 0.20 * 2 + 0.04 * 3 + 0.03 * 3 + 0.20 * 1, 2.93, places=9)
        halide_ox = {
            "Be": 2, "Zn": 2, "Zr": 4, "Ba": 2, "La": 3, "Al": 3, "Na": 1,
            "Ca": 2, "Sr": 2, "Mg": 2, "Yb": 3, "Th": 4,
            "F": -1, "Cl": -1, "Br": -1,
        }
        halide_systems = [s for s in systems if s["material_class"] == "Halide"]
        self.assertEqual(len(halide_systems), 6)
        for hs in halide_systems:
            net_charge = sum(el["atomic_fraction"] * halide_ox[el["element_symbol"]] for el in hs["elements"])
            self.assertAlmostEqual(
                net_charge,
                0.0,
                places=4,
                msg=f"Halide {hs['raw_formula']} ({hs['formula']}) violates charge neutrality: net={net_charge}",
            )

        # Typography hygiene across serialized outputs
        pua_re = re.compile(r"[\ue000-\uf8ff]")
        for rel_path in (
            "amorphous_systems.json",
            "data/amorphous_periodic_table_118.json",
            "amorphous_periodic_table_report.md",
            "index.html",
        ):
            txt = (ROOT / rel_path).read_text(encoding="utf-8")
            self.assertIsNone(pua_re.search(txt), f"PUA character found in {rel_path}")
            for bad_tok in (".cntdot.", ".apprx.", "AI2O3", r"\ensuremath", "ADVERTISEMENT RETURN TO ISSUE"):
                self.assertNotIn(bad_tok, txt, f"Forbidden artifact '{bad_tok}' found in {rel_path}")

        report_text = (ROOT / "amorphous_periodic_table_report.md").read_text(encoding="utf-8")
        self.assertIsNone(re.search(r"(?<!\d)-0\.0+(?!\d)", report_text))
        self.assertIn("`SiC_xN_{4-x}`", report_text)

        # ------------------------------------------------------------------
        # Gate 2: Signed Neutron Physics, S(Q)/g(r) Ordering & P(theta)/Voronoi
        # ------------------------------------------------------------------
        signed_targets = (
            ("H2O", "O–H", True),
            ("TiO2", "Ti–O", False),
            ("Li3PS4", "Li–S", False),
            ("Zr11Ti34Ni8Cu47", "Ti–Zr", False),
            ("MnSi", "Mn–Si", True),
        )
        for formula, pair_name, expect_null_matrix in signed_targets:
            gr = by_f[formula]["structural_characterization"]["rdf_gr"]
            is_null = bool(gr.get("is_neutron_null_matrix"))
            self.assertEqual(is_null, expect_null_matrix, f"{formula} is_neutron_null_matrix mismatch")
            if expect_null_matrix:
                self.assertLess(abs(float(gr["mean_neutron_b_fm"])), 1.0)
            rev_pair = "–".join(reversed(pair_name.split("–")))
            pair = next(p for p in gr["partial_pairs"] if p["pair"] in (pair_name, rev_pair))
            self.assertLess(float(pair["b_product_fm2"]), 0.0)
            self.assertEqual(pair["neutron_sign"], -1)
            self.assertLess(float(pair["neutron_weight"]), 0.0)
            if expect_null_matrix:
                self.assertIsNone(pair["faber_ziman_neutron_weight"])
            else:
                self.assertLess(float(pair["faber_ziman_neutron_weight"]), 0.0)

        for dip_f in ("H2O", "TiO2"):
            min_gn = min(y for _, y in by_f[dip_f]["structural_characterization"]["rdf_gr"]["neutron_curve_points"])
            self.assertLess(min_gn, -0.02, f"{dip_f} neutron g(r) must exhibit genuine negative dip (< -0.02)")

        tet_1_2_formulas = {
            s["formula"]
            for s in systems
            if s["system_tetrahedral_flag"] == 1 and len(s["elements"]) <= 2
        }
        for tet_f in sorted({"SiO2", "GeO2", "BeF2", "GeSe2"} | tet_1_2_formulas):
            gr = by_f[tet_f]["structural_characterization"]["rdf_gr"]
            pts = gr["xray_curve_points"]
            r1, r2 = float(gr["r1_A"]), float(gr["r2_A"])
            peak1 = max(y for x, y in pts if abs(x - r1) <= 0.25)
            peak2 = max(y for x, y in pts if abs(x - r2) <= 0.25)
            self.assertGreater(peak1, peak2, f"{tet_f} 1st-shell g_X ({peak1}) must exceed 2nd-shell g_X ({peak2})")

        for s in systems:
            sc = s["structural_characterization"]
            gr = sc["rdf_gr"]
            is_null = gr.get("neutron_formalism") == "null_matrix_differential_g_minus_1"
            for curve_key in ("xray_curve_points", "neutron_curve_points"):
                pts = gr[curve_key]
                expected_tail = 0.0 if (is_null and curve_key == "neutron_curve_points") else 1.0
                self.assertAlmostEqual(pts[-1][0], 7.20, places=2)
                self.assertLessEqual(abs(pts[-1][1] - expected_tail), 0.04, f"{s['formula']} {curve_key} tail taper failed")

            sq = sc["diffraction_sq"]
            q1 = float(sq["q1_inv_A"])
            sq_pts = sq["xray_curve_points"]
            local_peaks = [
                sq_pts[i][0]
                for i in range(1, len(sq_pts) - 1)
                if sq_pts[i][1] >= sq_pts[i - 1][1] and sq_pts[i][1] >= sq_pts[i + 1][1]
            ]
            self.assertTrue(local_peaks, f"{s['formula']} has no local S_X(Q) peaks")
            self.assertLessEqual(
                min(abs(lp - q1) for lp in local_peaks),
                0.25,
                f"{s['formula']} q1_inv_A={q1} is not within 0.25 A^-1 of any local S_X(Q) peak",
            )

        sio2_sq = by_f["SiO2"]["structural_characterization"]["diffraction_sq"]
        sio2_q1 = float(sio2_sq["q1_inv_A"])
        self.assertGreater(max(y for x, y in sio2_sq["xray_curve_points"] if abs(x - sio2_q1) <= 0.15), 1.30)
        self.assertGreater(max(y for x, y in sio2_sq["neutron_curve_points"] if abs(x - sio2_q1) <= 0.15), 1.10)

        ag_sq = by_f["Ag2PO3I"]["structural_characterization"]["diffraction_sq"]
        self.assertLessEqual(max(y for x, y in ag_sq["xray_curve_points"] if x <= 0.8), 0.40)

        # Wave P2_fix8 physics + regularity + source-level regression guarantees across all 247 systems
        import inspect
        import numpy as np
        from src.structural_characterization_data import (
            NEUTRON_COH_B_FM,
            _compute_coordination_conserving_curves,
        )

        # Source-level regression check: zero cos(...) bound-modulation dithering in AL box bounds
        import ast
        import textwrap
        curves_src = textwrap.dedent(inspect.getsource(_compute_coordination_conserving_curves))
        cos_lines = [ln.strip() for ln in curves_src.splitlines() if "cos(" in ln and not ln.strip().startswith("#")]
        for ln in cos_lines:
            self.assertIn(
                "flank_rise",
                ln,
                f"Unexpected cos() modulation outside flank_rise in _compute_coordination_conserving_curves: {ln}",
            )
        curves_ast = ast.parse(curves_src)
        for node in ast.walk(curves_ast):
            if isinstance(node, ast.Call):
                fn_name = (
                    node.func.attr
                    if isinstance(node.func, ast.Attribute)
                    else (node.func.id if isinstance(node.func, ast.Name) else "")
                )
                if fn_name == "cos":
                    self.assertIn("flank_rise", curves_src.splitlines()[node.lineno - 1])
        for bound_var in (
            "c_lb_mat",
            "c_ub_mat",
            "sx_floor",
            "sn_floor",
            "sx_cap",
            "sn_cap",
            "scoh_floor",
            "scoh_cap",
            "g_lo_mg",
            "g_hi_mg",
        ):
            for ln in curves_src.splitlines():
                if bound_var in ln and not ln.strip().startswith("#"):
                    self.assertNotIn(
                        "cos(",
                        ln,
                        f"Forbidden cos() bound modulation on {bound_var}: {ln.strip()}",
                    )

        self.assertEqual(
            {s["formula"] for s in systems if s["structural_characterization"]["rdf_gr"]["is_neutron_null_matrix"]},
            {"H2O", "MnSi"},
        )
        self.assertEqual(
            sum(1 for s in systems if s["structural_characterization"]["rdf_gr"]["neutron_formalism"] == "faber_ziman"),
            245,
        )
        self.assertEqual(
            by_f["Mn75C10P15"]["structural_characterization"]["rdf_gr"]["neutron_formalism"],
            "faber_ziman",
        )

        def _has_flat_shelf_sq(pts, q1_v: float = 2.0):
            """Strict C4 + D3 shelf & bound-clamping gate on S(Q) across ALL Q <= 12.0 A^-1."""
            # 1. Full-grid Q <= 12.0 check: reject ANY 4-pt 0.000-step flat shelf outside |y - 1.0| <= 0.005
            for i in range(len(pts) - 3):
                w4 = [float(pts[i + k][1]) for k in range(4)]
                if max(abs(v - 1.0) for v in w4) > 0.005 and (max(w4) - min(w4)) <= 1e-9:
                    return ("SQ_4pt_exact_flat_anyQ", pts[i][0], pts[i + 3][0], w4)

            for i in range(1, len(pts) - 1):
                q0 = float(pts[i][0])
                ym1, y0, y1 = float(pts[i - 1][1]), float(pts[i][1]), float(pts[i + 1][1])
                scale = max(1.0, abs(y0))
                if q0 <= 12.0 + 1e-9 and (q0 < q1_v - 0.05 or min(ym1, y0, y1) < 0.82 or max(ym1, y0, y1) > 1.18):
                    if max(abs(y0 - ym1), abs(y1 - y0)) <= 0.0015:
                        return ("SQ_3pt_flat_shelf", pts[i - 1][0], pts[i + 1][0], ym1, y0, y1)
                    if i >= 2:
                        w4 = [float(pts[k][1]) for k in (i - 2, i - 1, i, i + 1)]
                        if min(w4) < 0.82 or max(w4) > 1.18:
                            dys3 = [w4[k + 1] - w4[k] for k in range(3)]
                            if max(abs(d) for d in dys3) <= 0.002 * scale and (max(w4) - min(w4)) <= 0.0035 * scale:
                                return ("SQ_4pt_flat_shelf", pts[i - 2][0], pts[i + 1][0], w4)
                    if i >= 3:
                        w5 = [float(pts[k][1]) for k in (i - 3, i - 2, i - 1, i, i + 1)]
                        if min(w5) < 0.82 or max(w5) > 1.18:
                            dys4 = [w5[k + 1] - w5[k] for k in range(4)]
                            strict_mono = all(d >= 0.0015 for d in dys4) or all(d <= -0.0015 for d in dys4)
                            if (max(w5) - min(w5)) <= 0.005 * scale or (not strict_mono and max(abs(d) for d in dys4) <= 0.003 * scale and (max(w5) - min(w5)) <= 0.006 * scale):
                                return ("SQ_5pt_flat_shelf", pts[i - 3][0], pts[i + 1][0], w5)
                            if max(abs(d) for d in dys4) <= 0.008 * scale and (max(dys4) - min(dys4)) <= 0.002 * scale:
                                return ("SQ_5pt_linear_ramp", pts[i - 3][0], pts[i + 1][0], w5)
                    # G2: Catch 4-point constant-slope peak-top saws (S > 1.20) and 6-point low-Q/any-Q constant-slope ramps
                    if i >= 2:
                        w4_pk = [float(pts[k][1]) for k in (i - 2, i - 1, i, i + 1)]
                        if min(w4_pk) > 1.20:
                            dys3_pk = [w4_pk[k + 1] - w4_pk[k] for k in range(3)]
                            d2_2_pk = [w4_pk[k + 2] - 2.0 * w4_pk[k + 1] + w4_pk[k] for k in range(2)]
                            if max(abs(d) for d in dys3_pk) <= 0.025 * scale and max(abs(c) for c in d2_2_pk) <= 0.0015 * scale:
                                return ("SQ_4pt_peak_saw", pts[i - 2][0], pts[i + 1][0], w4_pk)
                    if i >= 4:
                        w6_lin = [float(pts[k][1]) for k in range(i - 4, i + 2)]
                        if min(w6_lin) < 0.82 or max(w6_lin) > 1.18:
                            dys5_lin = [w6_lin[k + 1] - w6_lin[k] for k in range(5)]
                            d2_4_lin = [w6_lin[k + 2] - 2.0 * w6_lin[k + 1] + w6_lin[k] for k in range(4)]
                            if 0.004 * scale <= max(abs(d) for d in dys5_lin) <= 0.025 * scale and max(abs(c) for c in d2_4_lin) <= 0.0015 * scale and abs(sum(d2_4_lin)) <= 0.0015 * scale:
                                return ("SQ_6pt_linear_ramp", pts[i - 4][0], pts[i + 1][0], w6_lin)
                # 2. Post-Q1 6-point bound-clamped ramp / modulated ceiling check outside [0.78, 1.20]
                if i >= 4 and float(pts[i - 4][0]) >= q1_v + 0.15 - 1e-9:
                    w6 = [float(pts[k][1]) for k in range(i - 4, i + 2)]
                    if min(w6) < 0.78 or max(w6) > 1.20:
                        dys5 = [w6[k + 1] - w6[k] for k in range(5)]
                        d2_4 = [w6[k + 2] - 2.0 * w6[k + 1] + w6[k] for k in range(4)]
                        if max(abs(d) for d in dys5) <= 0.018 * scale and max(abs(c) for c in d2_4) <= 0.0035 * scale:
                            return ("SQ_6pt_bound_ramp", pts[i - 4][0], pts[i + 1][0], w6)
                        strict_quad_sq = (min(d2_4) >= -0.0015 and sum(d2_4) >= 0.008 * scale) or (max(d2_4) <= 0.0015 and sum(d2_4) <= -0.008 * scale)
                        if (max(w6) - min(w6)) <= 0.032 * scale and not strict_quad_sq:
                            return ("SQ_6pt_modulated_cap", pts[i - 4][0], pts[i + 1][0], w6)
            return None

        def _has_flat_shelf_gr(pts, r1_v: float, is_null_n: bool = False):
            """Strict C4 + D3 + F4 real-space boxcar, tabletop & tilted/modulated wall-clamp gate on g(r)."""
            base_lo, base_hi = (-0.02, 0.02) if is_null_n else (0.97, 1.03)
            for i in range(1, len(pts) - 2):
                r0 = float(pts[i - 1][0])
                if r0 < r1_v + 0.15:
                    continue
                w4 = [float(pts[k][1]) for k in (i - 1, i, i + 1, i + 2)]
                if not is_null_n and max(w4) <= 0.025:
                    continue
                if max(w4) <= base_hi and min(w4) >= base_lo:
                    continue
                if (max(w4) - min(w4)) <= 1e-9:
                    return ("GR_4pt_boxcar", pts[i - 1][0], pts[i + 2][0], w4)
                if i + 3 < len(pts):
                    w5 = [float(pts[k][1]) for k in (i - 1, i, i + 1, i + 2, i + 3)]
                    if not (max(w5) <= base_hi and min(w5) >= base_lo):
                        if (max(w5) - min(w5)) <= 0.0015:
                            return ("GR_5pt_boxcar", pts[i - 1][0], pts[i + 3][0], w5)
                if i + 4 < len(pts):
                    w6 = [float(pts[k][1]) for k in (i - 1, i, i + 1, i + 2, i + 3, i + 4)]
                    if not (max(w6) <= base_hi and min(w6) >= base_lo) and (is_null_n or max(w6) > 0.12):
                        if (max(w6) - min(w6)) <= 0.003:
                            return ("GR_6pt_boxcar", pts[i - 1][0], pts[i + 4][0], w6)
                        outside_mro = (min(w6) < -0.14 or max(w6) > 0.14) if is_null_n else (min(w6) < 0.72 or max(w6) > 1.28)
                        d2 = [w6[k + 2] - 2.0 * w6[k + 1] + w6[k] for k in range(4)]
                        strict_quad = (min(d2) >= -0.0015 and sum(d2) >= 0.008) or (max(d2) <= 0.0015 and sum(d2) <= -0.008)
                        if outside_mro and (max(w6) - min(w6)) <= 0.035 and max(abs(c) for c in d2) <= 0.012 and not strict_quad:
                            return ("GR_6pt_tilted_wall", pts[i - 1][0], pts[i + 4][0], w6)
                        if i + 8 < len(pts):
                            w10 = [float(pts[k][1]) for k in range(i - 1, i + 9)]
                            if not (max(w10) <= base_hi and min(w10) >= base_lo) and (is_null_n or max(w10) > 0.12):
                                d2_8 = [w10[k + 2] - 2.0 * w10[k + 1] + w10[k] for k in range(8)]
                                strict_quad_10 = (min(d2_8) >= -0.0015 and sum(d2_8) >= 0.007) or (
                                    max(d2_8) <= 0.0015 and sum(d2_8) <= -0.007
                                )
                                _asym_ref = 0.0 if is_null_n else 1.0
                                _near_asym_10 = (max(abs(v) for v in w10) <= 0.08) if is_null_n else (min(w10) >= 0.90 and max(w10) <= 1.10)
                                _mono_decay_10 = (
                                    _near_asym_10
                                    and (max(w10) - min(w10)) >= 0.010
                                    and abs(w10[-1] - _asym_ref) < abs(w10[0] - _asym_ref) - 0.009
                                    and (all(w10[k + 1] >= w10[k] - 1e-9 for k in range(9)) or all(w10[k + 1] <= w10[k] + 1e-9 for k in range(9)))
                                )
                                if (max(w10) - min(w10)) <= 0.022 and not strict_quad_10 and not _mono_decay_10:
                                    return ("GR_10pt_tabletop", pts[i - 1][0], pts[i + 8][0], w10)
                if i + 6 < len(pts):
                    w8 = [float(pts[k][1]) for k in range(i - 1, i + 7)]
                    outside_mro_8 = (min(w8) < -0.14 or max(w8) > 0.14) if is_null_n else (min(w8) < 0.72 or max(w8) > 1.28)
                    if outside_mro_8 and not (max(w8) <= base_hi and min(w8) >= base_lo) and (is_null_n or max(w8) > 0.12):
                        d2_6 = [w8[k + 2] - 2.0 * w8[k + 1] + w8[k] for k in range(6)]
                        strict_quad_8 = (min(d2_6) >= -0.0015 and sum(d2_6) >= 0.010) or (max(d2_6) <= 0.0015 and sum(d2_6) <= -0.010)
                        if (max(w8) - min(w8)) <= 0.032 and not strict_quad_8:
                            return ("GR_8pt_wall_plateau", pts[i - 1][0], pts[i + 6][0], w8)
            return None

        def _count_lowq_sawtooth_flips(pts, q_max=1.6, amp_thr=0.015):
            low = [float(y) for q, y in pts if float(q) <= q_max + 1e-9]
            prev_sign = 0
            flips = 0
            for i in range(len(low) - 1):
                dy = low[i + 1] - low[i]
                if abs(dy) > amp_thr:
                    sgn = 1 if dy > 0 else -1
                    if prev_sign != 0 and sgn != prev_sign:
                        flips += 1
                    prev_sign = sgn
            return flips

        def _local_peak_qs(pts):
            return [
                float(pts[i][0])
                for i in range(1, len(pts) - 1)
                if float(pts[i][1]) > float(pts[i - 1][1]) and float(pts[i][1]) >= float(pts[i + 1][1])
            ]

        for s in systems:
            fm = s["formula"]
            sc = s["structural_characterization"]
            sq = sc["diffraction_sq"]
            rdf = sc["rdf_gr"]
            q1 = float(sq["q1_inv_A"])
            q2 = float(sq["second_peak_q2_inv_A"])
            r1_v = float(rdf["r1_A"])
            r2 = float(rdf["r2_A"])
            has_fsdp = bool(sq["has_fsdp"])
            pp = rdf["partial_pairs"]
            min_pair_r = min(float(p["r_ij_A"]) for p in pp)
            max_pair_r = max(float(p["r_ij_A"]) for p in pp)
            is_null = bool(rdf.get("is_neutron_null_matrix"))
            has_neg_b = is_null or any(NEUTRON_COH_B_FM.get(e["element_symbol"], 5.0) < 0 for e in s["elements"])
            b_bar_v = float(rdf["mean_neutron_b_fm"])
            b_sq_v = sum(
                float(e["atomic_fraction"]) * (NEUTRON_COH_B_FM[e["element_symbol"]] ** 2)
                for e in s["elements"]
            )
            al_b = (b_bar_v ** 2) / b_sq_v

            for key in ("xray_curve_points", "neutron_curve_points"):
                pts = sq[key]
                ys = [float(y) for _, y in pts]
                is_neg_n_curve = (key == "neutron_curve_points" and has_neg_b)
                if not is_neg_n_curve:
                    self.assertGreaterEqual(min(ys), 0.035, f"{fm} {key} min {min(ys)} < 0.035 (flat-clip risk)")
                    self.assertLessEqual(max(ys), 4.50, f"{fm} {key} max {max(ys)} > 4.50 (unphysical spike)")
                    self.assertLessEqual(
                        abs(ys[-1] - 1.0),
                        0.20,
                        f"{fm} {key} Q=12 end {ys[-1]:.3f} outside 1.0+/-0.20",
                    )
                    self.assertLessEqual(
                        _count_lowq_sawtooth_flips(pts),
                        2,
                        f"{fm} {key} lowQ sawtooth flips",
                    )
                    hi_dev = max(abs(float(y) - 1.0) for q, y in pts if float(q) >= 8.5)
                    self.assertLessEqual(
                        hi_dev,
                        0.35,
                        f"{fm} {key} high-Q dev {hi_dev:.3f} > 0.35",
                    )
                else:
                    icoh_pts = pts if is_null else [[q, (1.0 - al_b) + al_b * float(y)] for q, y in pts]
                    icoh_ys = [float(y) for _, y in icoh_pts]
                    self.assertGreaterEqual(
                        min(icoh_ys),
                        0.035,
                        f"{fm} {key} Keen I_coh/<b^2> min {min(icoh_ys)} < 0.035",
                    )
                    self.assertLessEqual(
                        max(icoh_ys),
                        4.50,
                        f"{fm} {key} Keen I_coh/<b^2> max {max(icoh_ys)} > 4.50",
                    )
                    self.assertLessEqual(
                        abs(icoh_ys[-1] - 1.0),
                        0.20,
                        f"{fm} {key} I_coh(12.0)/<b^2>={icoh_ys[-1]:.3f} outside 1.0+/-0.20",
                    )
                    self.assertLessEqual(
                        abs(ys[-1] - 1.0),
                        0.15,
                        f"{fm} {key} S_N(12.0)={ys[-1]:.3f} outside 1.0+/-0.15",
                    )
                    hi_sn = max(abs(float(y) - 1.0) for q, y in pts if float(q) >= 8.5)
                    self.assertLessEqual(
                        hi_sn,
                        0.40,
                        f"{fm} {key} S_N high-Q dev {hi_sn:.3f} > 0.40",
                    )
                    hi_icoh = max(abs(float(y) - 1.0) for q, y in icoh_pts if float(q) >= 8.5)
                    self.assertLessEqual(
                        hi_icoh,
                        0.30,
                        f"{fm} {key} icoh high-Q dev {hi_icoh:.3f} > 0.30",
                    )
                    self.assertLessEqual(
                        _count_lowq_sawtooth_flips(icoh_pts),
                        2,
                        f"{fm} {key} I_coh lowQ sawtooth flips",
                    )
                    self.assertLessEqual(
                        _count_lowq_sawtooth_flips(pts, amp_thr=0.015 / max(0.15, al_b if not is_null else 1.0)),
                        2,
                        f"{fm} {key} raw S_N lowQ sawtooth flips",
                    )
                self.assertIsNone(_has_flat_shelf_sq(pts, q1), f"{fm} {key} flat shelf / linear ramp detected")
                if not is_neg_n_curve:
                    if not has_fsdp:
                        low_ys = [float(y) for q, y in pts if float(q) < 0.72 * q1]
                        if low_ys:
                            self.assertLess(
                                max(low_ys),
                                0.25,
                                f"{fm} {key} spurious low-Q pre-peak {max(low_ys)} >= 0.25 before Q1={q1}",
                            )
                        low_pks = [
                            (pts[i][0], pts[i][1])
                            for i in range(1, len(pts) - 1)
                            if float(pts[i][0]) < 0.72 * q1
                            and float(pts[i][1]) > float(pts[i - 1][1])
                            and float(pts[i][1]) >= float(pts[i + 1][1])
                            and float(pts[i][1]) > 0.12
                        ]
                        self.assertFalse(low_pks, f"{fm} {key} interior low-Q peak {low_pks}")
                        q1_pks = [
                            float(pts[i][0])
                            for i in range(1, len(pts) - 1)
                            if 0.75 * q1 <= float(pts[i][0]) <= 1.22 * q1
                            and float(pts[i][1]) > float(pts[i - 1][1])
                            and float(pts[i][1]) >= float(pts[i + 1][1])
                        ]
                        self.assertEqual(
                            len(q1_pks),
                            1,
                            f"{fm} {key} non-unimodal Q1 peaks {q1_pks} around {q1}",
                        )
                        if s["material_class"] == "Metallic Glass":
                            post_q1 = [float(y) for q, y in pts if float(q) >= q1]
                            self.assertGreaterEqual(
                                min(post_q1),
                                0.34,
                                f"{fm} {key} MG post-Q1 trough {min(post_q1):.3f} < 0.34",
                            )
                            sec_q = [float(y) for q, y in pts if float(q) >= q1 + 0.9]
                            if sec_q:
                                self.assertLess(
                                    max(sec_q),
                                    0.80 * max(ys),
                                    f"{fm} {key} MG 2nd peak {max(sec_q):.3f} >= 0.80 * S(Q1)={max(ys):.3f}",
                                )
                            hi_osc = [float(y) for q, y in pts if float(q) >= q2 + 0.8]
                            if hi_osc:
                                self.assertLessEqual(
                                    max(hi_osc),
                                    1.55,
                                    f"{fm} {key} MG post-Q2 spike {max(hi_osc):.3f} > 1.55",
                                )
                            qs_arr = np.array([float(p[0]) for p in pts])
                            ys_arr = np.array([float(p[1]) for p in pts])
                            vq2 = float(np.interp(q2, qs_arr, ys_arr))
                            self.assertGreaterEqual(
                                vq2,
                                1.05,
                                f"{fm} {key} MG S(Q2={q2})={vq2:.3f} < 1.05",
                            )
                            pks_q2 = [
                                float(pts[i][0])
                                for i in range(1, len(pts) - 1)
                                if 0.82 * q2 <= float(pts[i][0]) <= 1.22 * q2
                                and float(pts[i][1]) > float(pts[i - 1][1])
                                and float(pts[i][1]) >= float(pts[i + 1][1])
                            ]
                            self.assertTrue(
                                1 <= len(pks_q2) <= 2,
                                f"{fm} {key} MG Q2 peaks={pks_q2} outside 1..2",
                            )
                            max_step_sq = float(np.max(np.abs(np.diff(ys_arr))))
                            self.assertLessEqual(
                                max_step_sq,
                                0.85,
                                f"{fm} {key} MG max_step={max_step_sq:.3f} > 0.85",
                            )
                            amp_q2 = float(np.max(np.abs(ys_arr[(qs_arr >= q2 - 0.5) & (qs_arr <= q2 + 0.8)] - 1.0)))
                            if np.any(qs_arr >= q2 + 2.0):
                                amp_hi = float(np.max(np.abs(ys_arr[qs_arr >= q2 + 2.0] - 1.0)))
                                self.assertLess(
                                    amp_hi,
                                    0.70 * amp_q2,
                                    f"{fm} {key} MG non-decaying high-Q env {amp_hi:.3f} vs {amp_q2:.3f}",
                                )
                    elif q1 >= 1.20:
                        low_ys = [float(y) for q, y in pts if float(q) <= 0.60 * q1]
                        if low_ys:
                            self.assertLess(
                                max(low_ys),
                                0.35,
                                f"{fm} {key} FSDP low-Q max={max(low_ys)} >= 0.35 before Q1={q1}",
                            )
                        if fm == "SiO2":
                            sio2_low = [float(y) for q, y in pts if float(q) <= 0.90]
                            self.assertLess(
                                max(sio2_low),
                                0.18,
                                f"SiO2 {key} low-Q <= 0.90 max={max(sio2_low)} >= 0.18",
                            )

            sq_x_pts = sq["xray_curve_points"]
            lps_x = [
                float(sq_x_pts[i][0])
                for i in range(1, len(sq_x_pts) - 1)
                if float(sq_x_pts[i][1]) >= float(sq_x_pts[i - 1][1])
                and float(sq_x_pts[i][1]) >= float(sq_x_pts[i + 1][1])
            ]
            self.assertTrue(lps_x, f"{fm} has no local S_X(Q) peaks")
            self.assertLessEqual(
                min(abs(lp - q1) for lp in lps_x),
                0.25,
                f"{fm} q1_inv_A={q1} not within 0.25 of local S_X(Q) peak {lps_x[:5]}",
            )

            for key in ("xray_curve_points", "neutron_curve_points"):
                pts = rdf[key]
                exp_tail = 0.0 if (is_null and key == "neutron_curve_points") else 1.0
                self.assertAlmostEqual(float(pts[-1][0]), 7.20, places=2)
                self.assertLessEqual(
                    abs(float(pts[-1][1]) - exp_tail),
                    0.04,
                    f"{fm} rdf {key} tail={pts[-1][1]} vs {exp_tail}",
                )
                for i in range(len(pts) - 1):
                    if float(pts[i][0]) >= 6.00:
                        step_diff = abs(float(pts[i + 1][1]) - float(pts[i][1]))
                        self.assertLess(
                            step_diff,
                            0.06,
                            f"{fm} rdf {key} step cliff at {pts[i][0]}: {step_diff:.3f}",
                        )
                self.assertIsNone(
                    _has_flat_shelf_gr(pts, r1_v, is_null and key == "neutron_curve_points"),
                    f"{fm} rdf {key} boxcar shelf detected",
                )
                if key == "xray_curve_points" or (key == "neutron_curve_points" and not has_neg_b):
                    r_mro_chk = max(4.50, r2 + 0.85)
                    mro_dev = [abs(float(y) - 1.0) for r_v, y in pts if float(r_v) >= r_mro_chk]
                    if mro_dev:
                        self.assertLess(
                            max(mro_dev),
                            0.65,
                            f"{fm} rdf {key} MRO spike max|g-1|={max(mro_dev):.3f} >= 0.65 (r >= {r_mro_chk:.2f})",
                        )
                    if s["material_class"] == "Metallic Glass":
                        mg_post = [float(y) for r_v, y in pts if float(r_v) >= r1_v + 0.30]
                        self.assertGreaterEqual(
                            min(mg_post),
                            0.33,
                            f"{fm} MG {key} inter-shell vacuum void min g={min(mg_post):.3f} < 0.33",
                        )
                        mg_sec = [float(y) for r_v, y in pts if float(r_v) >= 1.35 * max_pair_r]
                        if mg_sec:
                            self.assertLessEqual(
                                max(mg_sec),
                                1.54,
                                f"{fm} MG {key} 2nd-shell wall max g={max(mg_sec):.3f} > 1.54",
                            )
                for r_v, y_v in pts:
                    if float(r_v) < 0.80 * min_pair_r or (fm == "H2O" and float(r_v) <= 0.80) or (fm == "MnSi" and float(r_v) <= 1.80):
                        if key == "neutron_curve_points" and is_null:
                            self.assertLess(
                                abs(float(y_v)),
                                1e-6,
                                f"{fm} rdf {key} null-matrix hardcore violation at r={r_v}: {y_v} != 0.0",
                            )
                        else:
                            self.assertLess(
                                abs(float(y_v)),
                                0.02,
                                f"{fm} rdf {key} hardcore violation at r={r_v}: {y_v}",
                            )

            if is_null:
                self.assertTrue(
                    all(p.get("keen_null_matrix_weight") is not None for p in pp),
                    f"{fm} missing keen_null_matrix_weight",
                )
                self.assertTrue(
                    all(p.get("faber_ziman_neutron_weight") is None for p in pp),
                    f"{fm} faber_ziman_neutron_weight must be None for null-matrix",
                )
            else:
                self.assertTrue(
                    all(p.get("keen_null_matrix_weight") is None for p in pp),
                    f"{fm} keen_null_matrix_weight must be None outside null-matrix",
                )

        self.assertEqual(
            {s["formula"] for s in systems if s["structural_characterization"]["rdf_gr"].get("is_neutron_null_matrix")},
            {"H2O", "MnSi"},
        )

        # F1-F4 strict physics checks across all 247 systems
        from src.structural_characterization_data import NEUTRON_COH_B_FM as _b_coh_map
        for s_chk in systems:
            fm_chk = s_chk["formula"]
            rdf_chk = s_chk["structural_characterization"]["rdf_gr"]
            is_null_chk = bool(rdf_chk.get("is_neutron_null_matrix"))
            min_b_chk = min(_b_coh_map.get(e["element_symbol"], 5.0) for e in s_chk["elements"])
            if not is_null_chk and min_b_chk > 0.0:
                min_gn_chk = min(float(y) for _, y in rdf_chk["neutron_curve_points"])
                self.assertGreaterEqual(min_gn_chk, -0.001, f"F1 positive-b {fm_chk} g_N min {min_gn_chk:.3f} < -0.001")
        sio2_sx_pts = by_f["SiO2"]["structural_characterization"]["diffraction_sq"]["xray_curve_points"]
        self.assertGreaterEqual(
            max(float(y) for q, y in sio2_sx_pts if 2.75 <= float(q) <= 3.20),
            0.95,
            "F1 SiO2 S_X(Q2) must be >= 0.95",
        )
        aln_sn_pts = by_f["AlN"]["structural_characterization"]["diffraction_sq"]["neutron_curve_points"]
        self.assertLessEqual(
            max(abs(float(y) - 1.0) for q, y in aln_sn_pts if float(q) >= 9.0),
            0.15,
            "F1 AlN S_N(Q>=9.0) high-Q damping must stay within +/-0.15",
        )
        h2o_sq_f2 = by_f["H2O"]["structural_characterization"]["diffraction_sq"]
        h2o_rdf_f2 = by_f["H2O"]["structural_characterization"]["rdf_gr"]
        self.assertLessEqual(
            max(abs(float(y) - 1.0) for q, y in h2o_sq_f2["neutron_curve_points"] if float(q) >= 8.5),
            0.12,
            "F2 H2O S_N(Q>=8.5) must stay within +/-0.12",
        )
        h2o_gx_hi = [float(y) for r_v, y in h2o_rdf_f2["xray_curve_points"] if float(r_v) >= 5.2]
        self.assertGreaterEqual(min(h2o_gx_hi), 0.85, "F2 H2O g_X(r>=5.2) min < 0.85")
        self.assertLessEqual(max(h2o_gx_hi), 1.15, "F2 H2O g_X(r>=5.2) max > 1.15")
        self.assertIn("F_mol", h2o_sq_f2["source_detail"])

        # Unclamped negative Faber-Ziman S_N^FZ(Q) for strong negative-b_coh systems + dynamic sqYMin in index.html
        for nf in ("TiO2", "Li3PS4", "Mn26Al74", "Mn75C10P15", "Be18Zr25Ti40Ni8Cu9", "Zr11Ti34Ni8Cu47"):
            self.assertLess(
                min(float(y) for _, y in by_f[nf]["structural_characterization"]["diffraction_sq"]["neutron_curve_points"]),
                0.0,
                f"{nf} must exhibit negative Faber-Ziman S_N^FZ(Q)",
            )
        html_text_chk = (ROOT / "index.html").read_text(encoding="utf-8")
        self.assertIn("const sqYMin =", html_text_chk)

        # FSDP network glasses must exhibit distinct Q1 and Q2 local peaks in both X-ray and neutron S(Q)
        for net_f in ("SiO2", "GeO2", "Na2Si2O5", "ZnCl2", "BeF2", "GeSe2", "Se", "S"):
            sq_net = by_f[net_f]["structural_characterization"]["diffraction_sq"]
            nq1, nq2 = float(sq_net["q1_inv_A"]), float(sq_net["second_peak_q2_inv_A"])
            for key in ("xray_curve_points", "neutron_curve_points"):
                lps = _local_peak_qs(sq_net[key])
                self.assertTrue(
                    any(abs(lp - nq1) <= 0.25 for lp in lps),
                    f"{net_f} {key} missing Q1={nq1} peak among {lps}",
                )
                self.assertTrue(
                    any(abs(lp - nq2) <= 0.40 for lp in lps),
                    f"{net_f} {key} missing Q2={nq2} peak among {lps}",
                )

        # Specific benchmark curve & coordination assertions
        sio2_gx_pts = by_f["SiO2"]["structural_characterization"]["rdf_gr"]["xray_curve_points"]
        sio2_gx = {float(r): float(y) for r, y in sio2_gx_pts}
        sio2_pks = [
            float(sio2_gx_pts[i][0])
            for i in range(1, len(sio2_gx_pts) - 1)
            if 2.95 <= float(sio2_gx_pts[i][0]) <= 3.20
            and float(sio2_gx_pts[i][1]) > float(sio2_gx_pts[i - 1][1])
            and float(sio2_gx_pts[i][1]) >= float(sio2_gx_pts[i + 1][1])
        ]
        self.assertTrue(sio2_pks, "SiO2 xray_curve_points missing Si-Si 3.08A local maximum in [2.95, 3.20]")
        self.assertGreater(max(v for r, v in sio2_gx.items() if 2.95 <= r <= 3.20), 1.35)

        # H2O bounded S_X(Q), S_X(Q1) > S_X(Q2) > S_X(Q>=4.5), O-O & O...O 4.50A shells, smooth gap; BeF2/ZnCl2 M-M second shells
        h2o_sc = by_f["H2O"]["structural_characterization"]
        h2o_sx_pts = h2o_sc["diffraction_sq"]["xray_curve_points"]
        self.assertLess(max(float(y) for _, y in h2o_sx_pts), 3.5)
        self.assertLessEqual(
            max(abs(float(h2o_sx_pts[i + 1][1]) - float(h2o_sx_pts[i][1])) for i in range(len(h2o_sx_pts) - 1)),
            0.75,
        )
        h2o_q1_pks = [
            float(h2o_sx_pts[i][0])
            for i in range(1, len(h2o_sx_pts) - 1)
            if 1.40 <= float(h2o_sx_pts[i][0]) <= 2.20
            and float(h2o_sx_pts[i][1]) > float(h2o_sx_pts[i - 1][1])
            and float(h2o_sx_pts[i][1]) >= float(h2o_sx_pts[i + 1][1])
        ]
        self.assertEqual(len(h2o_q1_pks), 1, f"H2O S_X Q1 peaks in [1.40, 2.20]: {h2o_q1_pks}")
        self.assertTrue(1.55 <= h2o_q1_pks[0] <= 1.85, f"H2O S_X Q1 peak {h2o_q1_pks[0]} outside [1.55, 1.85]")
        self.assertGreater(
            max(float(y) for q, y in h2o_sc["diffraction_sq"]["neutron_curve_points"] if 1.50 <= float(q) <= 2.20),
            0.90,
        )
        h2o_sn_pts = h2o_sc["diffraction_sq"]["neutron_curve_points"]
        self.assertGreaterEqual(
            min(float(y) for _, y in h2o_sn_pts),
            0.08,
            f"H2O S_N min {min(float(y) for _, y in h2o_sn_pts):.3f} < 0.08",
        )
        h2o_sn_pk1 = max(float(y) for q, y in h2o_sn_pts if 1.65 <= float(q) <= 2.15)
        h2o_sn_post = max(float(y) for q, y in h2o_sn_pts if float(q) >= 2.25)
        self.assertGreater(
            h2o_sn_pk1,
            max(0.95, h2o_sn_post + 0.05),
            f"H2O S_N global peak violated: pk1={h2o_sn_pk1:.3f} vs post={h2o_sn_post:.3f}+0.05",
        )
        h2o_min_sx_hi = min(float(y) for q, y in h2o_sx_pts if float(q) >= 3.5)
        h2o_min_sn_hi = min(float(y) for q, y in h2o_sn_pts if float(q) >= 3.5)
        self.assertGreaterEqual(h2o_min_sx_hi, 0.70, f"H2O S_X(Q>=3.5) min={h2o_min_sx_hi:.3f} < 0.70")
        self.assertGreaterEqual(h2o_min_sn_hi, 0.75, f"H2O S_N(Q>=3.5) min={h2o_min_sn_hi:.3f} < 0.75")
        h2o_gn_pts = h2o_sc["rdf_gr"]["neutron_curve_points"]
        h2o_max_gn_5 = max(abs(float(y)) for r, y in h2o_gn_pts if float(r) >= 5.0)
        self.assertLessEqual(h2o_max_gn_5, 0.12, f"H2O |G_N(r>=5.0)| max={h2o_max_gn_5:.3f} > 0.12")
        h2o_sx_q1 = max(float(y) for q, y in h2o_sx_pts if abs(float(q) - 1.71) <= 0.15)
        h2o_sx_q2 = max(float(y) for q, y in h2o_sx_pts if abs(float(q) - 3.05) <= 0.25)
        h2o_sx_hi = max(float(y) for q, y in h2o_sx_pts if float(q) >= 4.50)
        self.assertGreater(h2o_sx_q1, h2o_sx_q2)
        self.assertGreater(h2o_sx_q2, h2o_sx_hi)
        # H1: Strict H2O S_N monotonicity on [0.4, 1.7], unimodal trough on [2.0, 3.3], and max|dS_N| <= 0.45
        h2o_sn_lo = [float(y) for q, y in h2o_sn_pts if 0.40 <= float(q) <= 1.70 + 1e-9]
        self.assertTrue(
            all(h2o_sn_lo[i + 1] >= h2o_sn_lo[i] - 1e-9 for i in range(len(h2o_sn_lo) - 1)),
            f"H2O S_N not non-decreasing on [0.4, 1.7]: {h2o_sn_lo}",
        )
        h2o_sn_mid_pks = [
            float(h2o_sn_pts[i][0])
            for i in range(1, len(h2o_sn_pts) - 1)
            if 2.10 <= float(h2o_sn_pts[i][0]) <= 3.20
            and float(h2o_sn_pts[i][1]) > float(h2o_sn_pts[i - 1][1])
            and float(h2o_sn_pts[i][1]) >= float(h2o_sn_pts[i + 1][1])
        ]
        self.assertEqual(h2o_sn_mid_pks, [], f"H2O S_N spurious mid-Q peaks in [2.1, 3.2]: {h2o_sn_mid_pks}")
        self.assertGreaterEqual(
            min(float(y) for q, y in h2o_sn_pts if 2.00 <= float(q) <= 3.30 + 1e-9),
            0.45,
            "H2O S_N trough in [2.0, 3.3] < 0.45",
        )
        self.assertLessEqual(
            max(abs(float(h2o_sn_pts[i + 1][1]) - float(h2o_sn_pts[i][1])) for i in range(len(h2o_sn_pts) - 1)),
            0.45,
            "H2O S_N max step > 0.45",
        )
        # H1: MnSi null-matrix differential G_N(r) provenance
        mnsi_gr_det = by_f["MnSi"]["structural_characterization"]["rdf_gr"]["source_detail"]
        self.assertIn("Keen", mnsi_gr_det)
        self.assertIn("null-matrix", mnsi_gr_det)
        # H2: Vitreloy 1 zero low-Q neutron pre-peak on Q < 0.75 * Q1
        vit_s = next(s for s in systems if "Be22.5" in s["formula"])
        vit_q1 = float(vit_s["structural_characterization"]["diffraction_sq"]["q1_inv_A"])
        vit_sn = vit_s["structural_characterization"]["diffraction_sq"]["neutron_curve_points"]
        vit_lo_pks = [
            float(vit_sn[i][0])
            for i in range(1, len(vit_sn) - 1)
            if float(vit_sn[i][0]) < 0.75 * vit_q1
            and float(vit_sn[i][1]) > float(vit_sn[i - 1][1])
            and float(vit_sn[i][1]) >= float(vit_sn[i + 1][1])
        ]
        self.assertEqual(vit_lo_pks, [], f"Vitreloy 1 spurious low-Q neutron pre-peak(s): {vit_lo_pks}")
        # H3: Covalent/oxide shell fidelity & S(Q1) hierarchy regressions (BeF2, Ag2PO3I, AlN, Al2O3, CaAl2O4)
        bef2_gx = by_f["BeF2"]["structural_characterization"]["rdf_gr"]["xray_curve_points"]
        bef2_pks = [
            float(bef2_gx[i][0])
            for i in range(1, len(bef2_gx) - 1)
            if 2.50 <= float(bef2_gx[i][0]) <= 4.60
            and float(bef2_gx[i][1]) > float(bef2_gx[i - 1][1])
            and float(bef2_gx[i][1]) >= float(bef2_gx[i + 1][1])
        ]
        self.assertLessEqual(len(bef2_pks), 2, f"BeF2 g_X ringing peaks in [2.5, 4.6]: {bef2_pks}")
        ag_gx = by_f["Ag2PO3I"]["structural_characterization"]["rdf_gr"]["xray_curve_points"]
        ag_po_pks = [
            float(ag_gx[i][0])
            for i in range(1, len(ag_gx) - 1)
            if 1.40 <= float(ag_gx[i][0]) <= 2.00
            and float(ag_gx[i][1]) > float(ag_gx[i - 1][1])
            and float(ag_gx[i][1]) >= float(ag_gx[i + 1][1])
        ]
        self.assertEqual(len(ag_po_pks), 1, f"Ag2PO3I g_X split P-O first shell: {ag_po_pks}")
        aln_gx = by_f["AlN"]["structural_characterization"]["rdf_gr"]["xray_curve_points"]
        aln_gap_pks = [
            float(aln_gx[i][0])
            for i in range(1, len(aln_gx) - 1)
            if 2.20 <= float(aln_gx[i][0]) <= 2.65
            and float(aln_gx[i][1]) > float(aln_gx[i - 1][1])
            and float(aln_gx[i][1]) >= float(aln_gx[i + 1][1])
        ]
        self.assertEqual(aln_gap_pks, [], f"AlN g_X spurious gap ghost peak(s) in [2.20, 2.65]: {aln_gap_pks}")
        for ox_fm in ("Al2O3", "CaAl2O4", "AlN"):
            ox_sq = by_f[ox_fm]["structural_characterization"]["diffraction_sq"]
            ox_q1 = float(ox_sq["q1_inv_A"])
            for ck in ("xray_curve_points", "neutron_curve_points"):
                cpts = ox_sq[ck]
                q1_pk = max(float(y) for q, y in cpts if 0.75 * ox_q1 <= float(q) <= 1.25 * ox_q1)
                post_pk = max(float(y) for q, y in cpts if float(q) >= ox_q1 + 0.90)
                self.assertGreaterEqual(q1_pk, 1.25, f"{ox_fm} {ck} S(Q1)={q1_pk:.3f} < 1.25")
                self.assertLessEqual(post_pk, 3.30, f"{ox_fm} {ck} post-Q1={post_pk:.3f} > 3.30")
            if ox_fm == "CaAl2O4":
                cpts = ox_sq["xray_curve_points"]
                q1_pk = max(float(y) for q, y in cpts if 0.75 * ox_q1 <= float(q) <= 1.25 * ox_q1)
                post_pk = max(float(y) for q, y in cpts if float(q) >= ox_q1 + 0.90)
                self.assertGreater(q1_pk, post_pk, f"CaAl2O4 xray S(Q1)={q1_pk:.3f} <= post-Q1={post_pk:.3f}")
        self.assertGreaterEqual(len(h2o_sc["rdf_gr"]["partial_pairs"]), 3)
        self.assertIn("O···O", {p["pair"] for p in h2o_sc["rdf_gr"]["partial_pairs"]})
        h2o_pts = h2o_sc["rdf_gr"]["xray_curve_points"]
        h2o_gx = {float(r): float(y) for r, y in h2o_pts}
        self.assertGreater(max(v for r, v in h2o_gx.items() if 2.65 <= r <= 2.90), 1.80)
        self.assertGreater(h2o_gx[4.5], 1.12)
        h2o_2nd_pks = [
            float(h2o_pts[i][0])
            for i in range(1, len(h2o_pts) - 1)
            if 3.85 <= float(h2o_pts[i][0]) <= 5.10
            and float(h2o_pts[i][1]) > float(h2o_pts[i - 1][1])
            and float(h2o_pts[i][1]) >= float(h2o_pts[i + 1][1])
        ]
        self.assertEqual(len(h2o_2nd_pks), 1, f"H2O g_X 2nd shell peaks={h2o_2nd_pks}")
        self.assertTrue(4.30 <= h2o_2nd_pks[0] <= 4.70, f"H2O g_X 2nd shell peak {h2o_2nd_pks[0]} outside [4.30, 4.70]")
        self.assertGreaterEqual(min(v for r, v in h2o_gx.items() if 3.10 <= r <= 3.80), 0.45)
        self.assertLess(h2o_gx[2.05], 0.40)
        self.assertLess(
            max(abs(float(h2o_pts[i + 1][1]) - float(h2o_pts[i][1])) for i in range(len(h2o_pts) - 1) if 1.95 <= float(h2o_pts[i][0]) <= 2.35),
            0.25,
        )
        li_gn_post32 = [
            float(y)
            for r, y in by_f["Li28GeP10S41"]["structural_characterization"]["rdf_gr"]["neutron_curve_points"]
            if float(r) >= 3.20
        ]
        self.assertGreaterEqual(
            min(li_gn_post32),
            -0.10,
            f"Li28GeP10S41 g_N(r>=3.2) min {min(li_gn_post32):.3f} < -0.10",
        )
        self.assertIn("Be–Be", {p["pair"] for p in by_f["BeF2"]["structural_characterization"]["rdf_gr"]["partial_pairs"]})
        self.assertIn("Zn–Zn", {p["pair"] for p in by_f["ZnCl2"]["structural_characterization"]["rdf_gr"]["partial_pairs"]})

        # Vitreloy 1 unimodal first coordination shell
        vit_gx_pts = by_f["Be22.5Zr41.2Ti13.8Ni10Cu12.5"]["structural_characterization"]["rdf_gr"]["xray_curve_points"]
        vit_pks = [
            float(vit_gx_pts[i][0])
            for i in range(1, len(vit_gx_pts) - 1)
            if 2.50 <= float(vit_gx_pts[i][0]) <= 3.35
            and float(vit_gx_pts[i][1]) > float(vit_gx_pts[i - 1][1])
            and float(vit_gx_pts[i][1]) >= float(vit_gx_pts[i + 1][1])
        ]
        self.assertEqual(len(vit_pks), 1, f"Vitreloy 1 first shell split doublet in [2.50, 3.35]: {vit_pks}")

        ag_gx = {float(r): float(y) for r, y in by_f["Ag2PO3I"]["structural_characterization"]["rdf_gr"]["xray_curve_points"]}
        self.assertGreater(
            max(v for r, v in ag_gx.items() if 2.70 <= r <= 3.00),
            max(v for r, v in ag_gx.items() if 2.10 <= r <= 2.45),
        )

        agbo2_gx = {float(r): float(y) for r, y in by_f["AgBO2"]["structural_characterization"]["rdf_gr"]["xray_curve_points"]}
        r_agbo2_pk = max((r for r in agbo2_gx if 2.00 <= r <= 2.55), key=lambda r: agbo2_gx[r])
        self.assertGreaterEqual(r_agbo2_pk, 2.25)
        self.assertLessEqual(r_agbo2_pk, 2.40)

        cosi_pp = {p["pair"]: float(p["cn_ij"]) for p in by_f["CoSi"]["structural_characterization"]["rdf_gr"]["partial_pairs"]}
        self.assertGreater(cosi_pp.get("Si–Si", 0.0), 2.0)

        # Sinkhorn partial coordination reciprocity & stoichiometry on Fe80B20, Ni80P20, Vitreloy 1
        def _dir_cns(sys_obj):
            fracs = {e["element_symbol"]: float(e["atomic_fraction"]) for e in sys_obj["elements"]}
            tot = {el: 0.0 for el in fracs}
            pair_map = {}
            for p in sys_obj["structural_characterization"]["rdf_gr"]["partial_pairs"]:
                ea, eb = p["pair"].split("–")
                cab = float(p["cn_ij"])
                cba = cab if ea == eb else cab * fracs[ea] / fracs[eb]
                tot[ea] += cab
                pair_map[(ea, eb)] = cab
                if ea != eb:
                    tot[eb] += cba
                    pair_map[(eb, ea)] = cba
            return tot, pair_map

        fe_b_tot, fe_b_map = _dir_cns(by_f["Fe80B20"])
        self.assertAlmostEqual(fe_b_tot["B"], 9.0, delta=0.25)
        self.assertAlmostEqual(fe_b_tot["Fe"], 12.2, delta=0.25)
        self.assertLess(fe_b_map[("B", "B")], 0.5)
        self.assertGreater(fe_b_map[("B", "Fe")], 8.3)

        ni_p_tot, ni_p_map = _dir_cns(by_f["Ni80P20"])
        self.assertAlmostEqual(ni_p_tot["P"], 9.0, delta=0.25)
        self.assertLess(ni_p_map[("P", "P")], 0.5)

        vit_sys = by_f["Be22.5Zr41.2Ti13.8Ni10Cu12.5"]
        self.assertEqual(len(vit_sys["structural_characterization"]["rdf_gr"]["partial_pairs"]), 15)
        vit_tot, _ = _dir_cns(vit_sys)
        self.assertAlmostEqual(vit_tot["Be"], 10.5, delta=0.25)
        self.assertAlmostEqual(vit_tot["Zr"], 13.5, delta=0.25)

        zr50_tot, _ = _dir_cns(by_f["Zr50Cu50"])
        self.assertTrue(11.3 <= zr50_tot["Cu"] <= 11.8 and 13.6 <= zr50_tot["Zr"] <= 14.2, f"Zr50Cu50 CNs={zr50_tot}")
        zr36_tot, _ = _dir_cns(by_f["Zr36Cu64"])
        self.assertTrue(11.6 <= zr36_tot["Cu"] <= 12.0 and 14.0 <= zr36_tot["Zr"] <= 14.5, f"Zr36Cu64 CNs={zr36_tot}")
        yb_tot, _ = _dir_cns(by_f["Mg17.5Yb62.5Cu5Zn15"])
        self.assertTrue(13.4 <= yb_tot["Yb"] <= 14.6 and 9.4 <= yb_tot["Cu"] <= 10.8, f"Mg17.5Yb62.5Cu5Zn15 CNs={yb_tot}")

        for unimodal_f in ("Si", "Ge", "GaAs", "GaN", "InP", "CdGeAs2"):
            self.assertIsNone(
                by_f[unimodal_f]["structural_characterization"]["bond_angle_distribution"]["inter_polyhedral_bridge_angle_deg"],
                f"{unimodal_f} P(theta) must be unimodal",
            )
        for thio_f in ("Li3PS4", "Li28GeP10S41"):
            self.assertEqual(
                by_f[thio_f]["structural_characterization"]["bond_angle_distribution"]["intra_polyhedral_angle_deg"],
                109.5,
            )
        b_ref = by_f.get("B4C") or by_f["B"]
        self.assertIn("B12", b_ref["structural_characterization"]["ring_or_voronoi_distribution"]["dominant_motif"])
        for mono_f in ("Ga", "Bi"):
            bar_labels = [
                b.get("label", "") for b in by_f[mono_f]["structural_characterization"]["ring_or_voronoi_distribution"]["bars"]
            ]
            self.assertFalse(any("15" in lbl and "CN" in lbl for lbl in bar_labels))
            self.assertNotIn("CN=15", bar_labels)

        # ------------------------------------------------------------------
        # Gate 3: SQLite Schema, Damped S_i, Formula Tokens, 3D Ligands & bd
        # ------------------------------------------------------------------
        conn = sqlite3.connect(str(ROOT / "amorphous_materials.db"))
        try:
            cur = conn.cursor()
            cur.execute("PRAGMA table_info(materials)")
            mat_cols = {row[1] for row in cur.fetchall()}
            for req_col in (
                "has_fsdp",
                "principal_peak_q1_inv_A",
                "fsdp_q1_inv_A",
                "system_tetrahedral_flag",
                "rc_is_direct_measurement",
                "rc_provenance",
                "critical_casting_diameter_mm",
            ):
                self.assertIn(req_col, mat_cols)

            # Verify hardened formula parser & Rc provenance behaviors
            from src.step2_parse_normalize import extract_gfa_metrics, parse_molar_counts

            for sep_formula, exp_parts, exp_o in (
                ("Na2O–3SiO2", 2, 7.0),
                ("Na2O—3SiO2", 2, 7.0),
                ("CaO·Nb2O5·2SiO2", 3, 10.0),
                ("CuSO4•5H2O", 2, 9.0),
                ("CaO⋅Nb2O5⋅2SiO2", 3, 10.0),
                ("CuSO4*5H2O", 2, 9.0),
                ("Na2O+3SiO2", 2, 7.0),
            ):
                cnts, n_parts = parse_molar_counts(sep_formula)
                self.assertEqual(n_parts, exp_parts, f"Part count mismatch for {sep_formula}")
                self.assertAlmostEqual(cnts["O"], exp_o, msg=f"Oxygen count mismatch for {sep_formula}")

            bracket_cnts, bracket_parts = parse_molar_counts("[Zr0.5Cu0.5]90Al10")
            self.assertEqual(bracket_parts, 1)
            self.assertAlmostEqual(bracket_cnts["Zr"], 45.0)
            self.assertAlmostEqual(bracket_cnts["Cu"], 45.0)
            self.assertAlmostEqual(bracket_cnts["Al"], 10.0)

            pu_cnts, pu_parts = parse_molar_counts("PuO2")
            self.assertEqual(pu_parts, 1)
            self.assertEqual(pu_cnts, {"Pu": 1.0, "O": 2.0})
            og_cnts, og_parts = parse_molar_counts("Og")
            self.assertEqual(og_parts, 1)
            self.assertEqual(og_cnts, {"Og": 1.0})

            for bad_f in (
                "Zz2O3", "Xx", "D2O", "SiO2@", "Si?O2", "fooSiO2",
                "Si0O2", "Si()O2", "Si(O2", "Si[O2)",
                "-SiO2", "SiO2-", "SiO2–", "SiO2--Al2O3", "SiO2+-Al2O3",
                "XxO2", "SiO2!", "Ca((PO3)2", "",
            ):
                with self.assertRaises(ValueError, msg=f"Expected ValueError for invalid formula {bad_f!r}"):
                    parse_molar_counts(bad_f)

            dir_rc = extract_gfa_metrics("critical cooling rate 0.067 K/s", "", "bulk_melt_quenched", "Metallic Glass", "Pd42.5Cu30Ni7.5P20")
            self.assertTrue(dir_rc["rc_is_direct_measurement"])
            self.assertEqual(dir_rc["rc_provenance"], "measured")
            self.assertEqual(dir_rc["estimated_log10_rc_K_per_s"], -1.17)

            for lev_f in ("CaAl2O4", "Y3Al5O12", "MgSiO3", "BaB4O7", "BaTi2O5"):
                lev_rc = extract_gfa_metrics("aerodynamic levitation", "", "rapid_quenched_ribbon", "Oxide", lev_f)
                self.assertFalse(lev_rc["rc_is_direct_measurement"])
                self.assertEqual(lev_rc["estimated_log10_rc_K_per_s"], 2.5)
                self.assertEqual(lev_rc["rc_provenance"], "regime_estimate")

            splat_rc = extract_gfa_metrics("splat-quenched on metal block", "", "rapid_quenched_ribbon", "Oxide", "Bi2B4O9")
            self.assertFalse(splat_rc["rc_is_direct_measurement"])
            self.assertEqual(splat_rc["estimated_log10_rc_K_per_s"], 5.5)
            self.assertEqual(splat_rc["rc_provenance"], "regime_estimate")

            chem_rc = extract_gfa_metrics("ball milling", "", "chemical_solid_state", "Chalcogenide", "Na3PS4")
            self.assertFalse(chem_rc["rc_is_direct_measurement"])
            self.assertIsNone(chem_rc["estimated_log10_rc_K_per_s"])
            self.assertIsNone(chem_rc["rc_provenance"])

            # Verify SQLite DB Rc provenance 3-state enum and values for key catalog systems
            cur.execute("SELECT DISTINCT rc_provenance FROM materials")
            prov_vals = {row[0] for row in cur.fetchall()}
            self.assertTrue(prov_vals.issubset({"measured", "regime_estimate", None}))

            cur.execute(
                "SELECT raw_formula, formula, log10_rc_K_per_s, rc_is_direct_measurement, rc_provenance "
                "FROM materials WHERE raw_formula IN ('Pd42.5Cu30Ni7.5P20', 'CaAl2O4', 'Y3Al5O12', 'MgSiO3', 'BaB4O7', 'BaTi2O5', 'Bi2B4O9', 'Na3PS4')"
            )
            rc_db_rows = {row[0]: row for row in cur.fetchall()}
            self.assertEqual(rc_db_rows["Pd42.5Cu30Ni7.5P20"][1], "Pd42.5Ni7.5Cu30P20")
            self.assertAlmostEqual(rc_db_rows["Pd42.5Cu30Ni7.5P20"][2], -1.17, places=2)
            self.assertEqual(rc_db_rows["Pd42.5Cu30Ni7.5P20"][3], 1)
            self.assertEqual(rc_db_rows["Pd42.5Cu30Ni7.5P20"][4], "measured")

            for lev_f in ("CaAl2O4", "Y3Al5O12", "MgSiO3", "BaB4O7", "BaTi2O5"):
                self.assertAlmostEqual(rc_db_rows[lev_f][2], 2.5, places=2)
                self.assertEqual(rc_db_rows[lev_f][3], 0)
                self.assertEqual(rc_db_rows[lev_f][4], "regime_estimate")

            self.assertAlmostEqual(rc_db_rows["Bi2B4O9"][2], 5.5, places=2)
            self.assertEqual(rc_db_rows["Bi2B4O9"][3], 0)
            self.assertEqual(rc_db_rows["Bi2B4O9"][4], "regime_estimate")

            self.assertIsNone(rc_db_rows["Na3PS4"][2])
            self.assertEqual(rc_db_rows["Na3PS4"][3], 0)
            self.assertIsNone(rc_db_rows["Na3PS4"][4])

            cur.execute(
                "SELECT formula, has_fsdp, fsdp_q1_inv_A, principal_peak_q1_inv_A, structural_characterization_json "
                "FROM materials WHERE class = 'Metallic Glass'"
            )
            mg_rows = cur.fetchall()
            self.assertEqual(len(mg_rows), 83)
            for _f, has_fsdp, fsdp_q1, pp_q1, sc_json in mg_rows:
                self.assertEqual(has_fsdp, 0)
                self.assertIsNone(fsdp_q1)
                self.assertGreater(pp_q1, 1.5)
                sq_db = json.loads(sc_json)["diffraction_sq"]
                self.assertFalse(sq_db["has_fsdp"])
                self.assertIsNone(sq_db["fsdp_q1_inv_A"])
                self.assertGreater(sq_db["principal_peak_q1_inv_A"], 1.5)

            cur.execute("SELECT formula, log10_rc_K_per_s FROM materials WHERE synthesis_regime = 'chemical_solid_state'")
            chem_rows = cur.fetchall()
            self.assertEqual(len(chem_rows), 15)
            for f_name, log_rc in chem_rows:
                self.assertIsNone(log_rc, f"chemical_solid_state row {f_name} must have log10_rc_K_per_s IS NULL")

            cur.execute("SELECT SUM(system_tetrahedral_flag) FROM materials")
            self.assertEqual(cur.fetchone()[0], 133)
        finally:
            conn.close()

        pt_payload = json.loads((ROOT / "data" / "amorphous_periodic_table_118.json").read_text(encoding="utf-8"))
        el_by_sym = {e["symbol"]: e for e in pt_payload["elements"]}
        sro_by_formula = pt_payload["systems_sro_by_formula"]
        mg_formulas = {s["formula"] for s in systems if s["material_class"] == "Metallic Glass"}
        for mg_f in mg_formulas:
            sq_pt = sro_by_formula[mg_f]["diffraction_sq"]
            self.assertFalse(sq_pt["has_fsdp"])
            self.assertIsNone(sq_pt["fsdp_q1_inv_A"])
            self.assertGreater(sq_pt["principal_peak_q1_inv_A"], 1.5)
        for el in pt_payload["elements"]:
            for vs in el.get("verified_systems", []):
                if vs["material_class"] == "Metallic Glass":
                    self.assertFalse(vs["has_fsdp"])
                    self.assertIsNone(vs["fsdp_q1_inv_A"])
                    self.assertGreater(vs["principal_peak_q1_inv_A"], 1.5)

        stats_data = json.loads((ROOT / "data" / "statistical_analysis_results.json").read_text(encoding="utf-8"))
        stats_by_sym = {e["element_symbol"]: e for e in stats_data["element_ranking_by_induction_score"]}
        full_scores = [stats_by_sym[e["symbol"]]["amorphous_induction_score"] for e in pt_payload["elements"] if e["fill_mode"] == "full"]
        n1_mod_scores = [
            stats_by_sym[e["symbol"]]["amorphous_induction_score"]
            for e in pt_payload["elements"]
            if e["fill_mode"] == "half" and e["occurrence_count"] == 1
        ]
        self.assertGreater(min(full_scores), max(n1_mod_scores))

        from src.step5_generate_report import CRYSTALLINE_TO_AMORPHOUS_CONVERSION_EXAMPLES

        for ex in CRYSTALLINE_TO_AMORPHOUS_CONVERSION_EXAMPLES:
            am_sys = ex["amorphous_system"]
            for forbidden in ("Fe78Si9B13", "FeSi", "Tb3Si17", "Gd3Ge17", "CdGeP2"):
                self.assertNotIn(
                    forbidden,
                    am_sys,
                    f"Off-paper system {forbidden} must not appear in conversion example amorphous_system {am_sys!r}",
                )

        for sym, exp_len in (("I", 0), ("F", 0), ("K", 0), ("V", 0), ("C", 1), ("B", 2), ("P", 2)):
            self.assertEqual(len(el_by_sym[sym]["conversion_examples"]), exp_len, f"{sym} conversion_examples count mismatch")

        active_els = [e for e in pt_payload["elements"] if e["occurrence_count"] > 0]
        self.assertEqual(len(active_els), 78)
        for el in active_els:
            sym = el["symbol"]
            lig = el["motif_3d"].get("ligand_symbol")
            if lig and lig != sym:
                cooc = sum(
                    1
                    for s in systems
                    if any(x["element_symbol"] == sym for x in s["elements"])
                    and any(x["element_symbol"] == lig for x in s["elements"])
                )
                self.assertGreaterEqual(cooc, 1, f"{sym} motif_3d ligand {lig} has 0 co-occurrences")

        self.assertEqual(el_by_sym["F"]["motif_3d"]["ligand_symbol"], "Al")
        self.assertNotIn("BaF4", json.dumps(el_by_sym["F"]["motif_3d"]))
        self.assertEqual(el_by_sym["I"]["motif_3d"]["ligand_symbol"], "Ag")
        self.assertNotIn("OsO4", json.dumps(el_by_sym["Os"]["motif_3d"]))
        for sym in ("Te", "Pb", "Tl", "Th", "Bi", "Rb", "Cs", "Ba", "Eu", "U"):
            self.assertNotIn("BMG", json.dumps(el_by_sym[sym]["motif_3d"]))

        pipeline_ast = ast.parse((ROOT / "run_pipeline.py").read_text(encoding="utf-8"))
        bd_calls: list[tuple[int, bool]] = []

        def _walk_pipeline(node: ast.AST, in_sync_beads: bool) -> None:
            if isinstance(node, ast.If) and isinstance(node.test, ast.Name) and node.test.id == "sync_beads":
                for child in node.body:
                    _walk_pipeline(child, True)
                for child in node.orelse:
                    _walk_pipeline(child, False)
                return
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "run_bd_cmd":
                bd_calls.append((node.lineno, in_sync_beads))
            for child in ast.iter_child_nodes(node):
                _walk_pipeline(child, in_sync_beads)

        _walk_pipeline(pipeline_ast, False)
        self.assertGreater(len(bd_calls), 0)
        for lineno, is_gated in bd_calls:
            self.assertTrue(is_gated, f"run_bd_cmd at run_pipeline.py:{lineno} is not gated by `if sync_beads:`")

        # ------------------------------------------------------------------
        # Gate 4: Subprocess Node.js Runtime Execution of index.html JS
        # ------------------------------------------------------------------
        html_text = (ROOT / "index.html").read_text(encoding="utf-8")
        data_marker = "window.AMORPHOUS_DATA = "
        data_start = html_text.index(data_marker) + len(data_marker)
        data_end = html_text.index(";\n\n(function()", data_start)
        data_literal = html_text[data_start:data_end]
        self.assertNotIn("</script", data_literal.lower())

        js_harness = r"""
const fs = require('fs');
const vm = require('vm');
const assert = require('assert');

const html = fs.readFileSync('index.html', 'utf8');
const scripts = [...html.matchAll(/<script[^>]*>([\s\S]*?)<\/script>/g)].map(m => m[1]);
const mainScript = scripts.find(s => s.includes('window.AMORPHOUS_DATA ='));
assert(mainScript, 'Main inline script not found in index.html');

class MockClassList {
  constructor(el) { this.el = el; this.set = new Set(); }
  _syncFrom(clsStr) {
    this.set = new Set(String(clsStr || '').split(/\s+/).filter(Boolean));
  }
  _syncTo() { this.el._className = [...this.set].join(' '); }
  add(...tokens) { tokens.forEach(t => { if (t) this.set.add(t); }); this._syncTo(); }
  remove(...tokens) { tokens.forEach(t => this.set.delete(t)); this._syncTo(); }
  toggle(token, force) {
    if (force === undefined) {
      if (this.set.has(token)) { this.set.delete(token); this._syncTo(); return false; }
      this.set.add(token); this._syncTo(); return true;
    }
    if (force) this.set.add(token); else this.set.delete(token);
    this._syncTo();
    return Boolean(force);
  }
  contains(token) { return this.set.has(token); }
}

class MockStyle {
  constructor() { this.props = {}; }
  setProperty(k, v) { this.props[k] = String(v); }
  getPropertyValue(k) { return this.props[k] || ''; }
}

class MockElement {
  constructor(tagName = 'div', id = '', className = '', dataset = {}) {
    this.tagName = String(tagName).toUpperCase();
    this._id = id;
    this._className = '';
    this.classList = new MockClassList(this);
    this.style = new MockStyle();
    this.dataset = { ...dataset };
    this.attributes = {};
    this.children = [];
    this.parentNode = null;
    this._innerHTML = '';
    this.textContent = '';
    this.value = '';
    this.clientWidth = 580;
    this.clientHeight = 270;
    this.tabIndex = 0;
    this.options = [];
    if (className) this.className = className;
    if (id) byId.set(id, this);
  }
  get id() { return this._id; }
  set id(v) {
    if (this._id && byId.get(this._id) === this) byId.delete(this._id);
    this._id = String(v || '');
    if (this._id) byId.set(this._id, this);
  }
  get className() { return this._className; }
  set className(v) { this._className = String(v || ''); this.classList._syncFrom(this._className); }
  get innerHTML() { return this._innerHTML; }
  set innerHTML(v) { this._innerHTML = String(v || ''); }
  appendChild(child) {
    child.parentNode = this;
    this.children.push(child);
    return child;
  }
  removeChild(child) {
    const idx = this.children.indexOf(child);
    if (idx >= 0) this.children.splice(idx, 1);
    child.parentNode = null;
    return child;
  }
  remove() {
    if (this.parentNode) this.parentNode.removeChild(this);
  }
  setAttribute(k, v) {
    this.attributes[k] = String(v);
    if (k.startsWith('data-')) {
      const camel = k.slice(5).replace(/-([a-z])/g, (_, c) => c.toUpperCase());
      this.dataset[camel] = String(v);
    }
  }
  getAttribute(k) { return this.attributes[k] ?? null; }
  click() { if (typeof this.onclick === 'function') this.onclick(); }
  closest() { return null; }
}

const byId = new Map();
const docBody = new MockElement('body', 'docBody');
const allStaticNodes = [];
function mk(tag, id, cls, dataset = {}) {
  const el = new MockElement(tag, id, cls, dataset);
  docBody.appendChild(el);
  allStaticNodes.push(el);
  return el;
}

// Required DOM elements referenced by index.html JS
[
  ['div', 'ptableGrid', 'ptable-grid'],
  ['div', 'heatmapLegendBar', 'heatmap-legend-bar'],
  ['input', 'searchInput', 'search-input'],
  ['button', 'searchClearBtn', 'search-clear'],
  ['button', 'btnMoreFilters', 'filter-btn'],
  ['div', 'moreFiltersPanel', ''],
  ['span', 'moreFiltersBadge', ''],
  ['div', 'kpi-all', 'kpi-pill'],
  ['div', 'kpi-full', 'kpi-pill'],
  ['div', 'kpi-half', 'kpi-pill'],
  ['div', 'kpi-tet', 'kpi-pill'],
  ['div', 'kpi-none', 'kpi-pill'],
  ['section', 'view-ptable', 'main-view active'],
  ['section', 'view-advantages', 'main-view'],
  ['section', 'view-calculator', 'main-view'],
  ['div', 'advDomainChips', ''],
  ['div', 'advDomainBanner', ''],
  ['div', 'advCardsGrid', ''],
  ['input', 'calcFormulaInput', 'calc-input'],
  ['div', 'calcResultsCard', ''],
  ['div', 'drawerBackdrop', 'drawer-backdrop'],
  ['aside', 'inspectionDrawer', 'inspection-drawer'],
  ['div', 'drawerBadge', 'drawer-el-badge'],
  ['span', 'drawerZ', ''],
  ['span', 'drawerTet', ''],
  ['div', 'drawerSym', ''],
  ['div', 'drawerMass', ''],
  ['h2', 'drawerName', ''],
  ['span', 'drawerFillTag', 'fill-mode-tag'],
  ['div', 'drawerRoleSub', ''],
  ['button', 'tabBtnSystems', 'drawer-tab', { tab: 'systems' }],
  ['button', 'tabBtnStructure', 'drawer-tab', { tab: 'structure' }],
  ['div', 'pane-overview', 'tab-pane active'],
  ['div', 'pane-systems', 'tab-pane'],
  ['div', 'pane-structure', 'tab-pane'],
  ['div', 'canvasHolder', 'canvas-holder'],
  ['h3', 'motifTitle', ''],
  ['p', 'motifCoord', ''],
  ['div', 'motifCaption', ''],
  ['div', 'overviewScorecard', ''],
  ['div', 'overviewAdvCallout', ''],
  ['div', 'overviewBreakdown', ''],
  ['input', 'sysSearchInput', 'sys-search'],
  ['div', 'drawerSystemsList', ''],
  ['div', 'drawerPartnerChips', ''],
  ['div', 'drawerCorrTableWrap', ''],
  ['div', 'drawerMechanism', ''],
  ['div', 'drawerAtomicGrid', ''],
  ['div', 'drawerConversions', ''],
  ['select', 'structSysSelect', ''],
  ['div', 'structElementSummary', ''],
  ['div', 'structPlotsContainer', ''],
  ['button', 'probeBtnXray', ''],
  ['button', 'probeBtnNeutron', ''],
  ['button', 'btnAutoRotate', ''],
  ['button', 'btnPolyCage', ''],
  ['div', 'modal3D', 'modal-3d'],
  ['div', 'modal3DTitle', ''],
  ['div', 'modal3DSub', ''],
  ['div', 'modal3DCanvas', ''],
  ['div', 'modalGuide', 'modal-guide'],
  ['select', 'colorModeSelect', ''],
].forEach(([t, id, c, d]) => mk(t, id, c, d || {}));

mk('button', '', 'drawer-tab active', { tab: 'overview' });
['ptable', 'advantages', 'calculator'].forEach(v => mk('button', '', 'view-tab' + (v === 'ptable' ? ' active' : ''), { view: v }));
[
  'all', 'full', 'half', 'tet', 'none',
  'class:Oxide', 'class:Chalcogenide', 'class:Metallic Glass', 'class:Covalent Network', 'class:Halide',
  'regime:bulk_melt_quenched', 'regime:rapid_quenched_ribbon', 'regime:vapor_thin_film', 'regime:chemical_solid_state',
].forEach(f => mk('button', '', 'filter-btn', { filter: f }));

function collectAll(node, acc = []) {
  acc.push(node);
  for (const ch of node.children) collectAll(ch, acc);
  return acc;
}

function matchesSelector(el, sel) {
  if (sel.includes(' ')) return false;
  let s = sel;
  let attrKey = null, attrVal = null;
  const attrMatch = s.match(/\[([^\]=]+)="([^"]*)"\]/);
  if (attrMatch) {
    attrKey = attrMatch[1];
    attrVal = attrMatch[2];
    s = s.replace(attrMatch[0], '');
  }
  const classes = s.split('.').filter(Boolean);
  for (const c of classes) {
    if (!el.classList.contains(c)) return false;
  }
  if (attrKey) {
    if (attrKey.startsWith('data-')) {
      const camel = attrKey.slice(5).replace(/-([a-z])/g, (_, c) => c.toUpperCase());
      if (el.dataset[camel] !== attrVal) return false;
    } else if (el.attributes[attrKey] !== attrVal) {
      return false;
    }
  }
  return true;
}

const blobStore = new Map();
let lastDownload = null;
let rafCounter = 0;
const activeRafIds = new Set();
let rafScheduledCount = 0;
let rafCancelledCount = 0;
let renderCount = 0;
let disposeCount = 0;
let forceContextLossCount = 0;
const pendingShortTimers = [];

const MockTHREE = {
  DoubleSide: 2,
  Vector3: class Vector3 {
    constructor(x = 0, y = 0, z = 0) { this.x = x; this.y = y; this.z = z; }
    set(x, y, z) { this.x = x; this.y = y; this.z = z; return this; }
    copy(v) { this.x = v.x; this.y = v.y; this.z = v.z; return this; }
    subVectors(a, b) { this.x = a.x - b.x; this.y = a.y - b.y; this.z = a.z - b.z; return this; }
    addVectors(a, b) { this.x = a.x + b.x; this.y = a.y + b.y; this.z = a.z + b.z; return this; }
    multiplyScalar(s) { this.x *= s; this.y *= s; this.z *= s; return this; }
    length() { return Math.hypot(this.x, this.y, this.z) || 1; }
    clone() { return new MockTHREE.Vector3(this.x, this.y, this.z); }
    normalize() { const l = this.length(); this.x /= l; this.y /= l; this.z /= l; return this; }
  },
  Scene: class Scene {
    constructor() { this.children = []; }
    add(o) { this.children.push(o); }
    traverse(fn) {
      const visit = o => { fn(o); (o.children || []).forEach(visit); };
      this.children.forEach(visit);
    }
    clear() { this.children = []; }
  },
  PerspectiveCamera: class PerspectiveCamera {
    constructor() { this.position = new MockTHREE.Vector3(); }
  },
  WebGLRenderer: class WebGLRenderer {
    constructor() { this.domElement = new MockElement('canvas'); }
    setSize() {}
    setPixelRatio() {}
    render() { renderCount += 1; }
    dispose() { disposeCount += 1; }
    forceContextLoss() { forceContextLossCount += 1; }
  },
  AmbientLight: class AmbientLight {},
  DirectionalLight: class DirectionalLight {
    constructor() { this.position = new MockTHREE.Vector3(); }
  },
  Group: class Group {
    constructor() {
      this.children = [];
      this.rotation = { x: 0, y: 0, z: 0, set(x, y, z) { this.x = x; this.y = y; this.z = z; } };
    }
    add(o) { this.children.push(o); }
  },
  OrbitControls: class OrbitControls {
    update() {}
    dispose() {}
    reset() {}
  },
  SphereGeometry: class SphereGeometry { dispose() {} },
  CylinderGeometry: class CylinderGeometry { dispose() {} },
  BufferGeometry: class BufferGeometry {
    setAttribute() {}
    setIndex() {}
    computeVertexNormals() {}
    dispose() {}
  },
  Float32BufferAttribute: class Float32BufferAttribute {},
  MeshPhysicalMaterial: class MeshPhysicalMaterial { dispose() {} },
  MeshStandardMaterial: class MeshStandardMaterial { dispose() {} },
  Mesh: class Mesh {
    constructor(g, m) {
      this.geometry = g;
      this.material = m;
      this.position = new MockTHREE.Vector3();
      this.quaternion = { setFromUnitVectors() {} };
      this.visible = true;
    }
  },
};

const context = {
  console,
  Math,
  Number,
  String,
  Boolean,
  Array,
  Object,
  Set,
  Map,
  JSON,
  RegExp,
  Error,
  isNaN,
  THREE: MockTHREE,
  Blob: class Blob {
    constructor(parts, opts) {
      this.content = parts.join('');
      this.type = (opts && opts.type) || '';
    }
  },
  URL: {
    createObjectURL(blob) {
      const u = 'blob:mock/' + (blobStore.size + 1);
      blobStore.set(u, blob);
      return u;
    },
    revokeObjectURL() {},
  },
  requestAnimationFrame(fn) {
    rafCounter += 1;
    rafScheduledCount += 1;
    activeRafIds.add(rafCounter);
    return rafCounter;
  },
  cancelAnimationFrame(id) {
    if (activeRafIds.delete(id)) rafCancelledCount += 1;
  },
  setTimeout(fn, delay) {
    if ((delay || 0) <= 100) pendingShortTimers.push(fn);
    return pendingShortTimers.length;
  },
  clearTimeout() {},
  document: {
    hidden: false,
    body: docBody,
    getElementById(id) { return byId.get(id) || null; },
    querySelectorAll(sel) {
      return collectAll(docBody).filter(el => matchesSelector(el, sel));
    },
    querySelector(sel) {
      return collectAll(docBody).find(el => matchesSelector(el, sel)) || null;
    },
    createElement(tag) {
      const el = new MockElement(tag);
      if (String(tag).toLowerCase() === 'a') {
        el.click = () => {
          const blob = blobStore.get(el.href);
          lastDownload = { filename: el.download, content: blob ? blob.content : '' };
        };
      }
      return el;
    },
    addEventListener() {},
  },
};
context.window = context;

vm.runInNewContext(mainScript, context);

function flushShortTimers() {
  while (pendingShortTimers.length) {
    const fn = pendingShortTimers.shift();
    fn();
  }
}

// 1. Formula Calculator checks (optimal, moderate, poor + <r> on ZrO2 & Ta2O5)
const calcChecks = {
  optimal: [
    'Se', 'SiO2', 'GeSe2', 'As2Se3', 'BeF2', 'ZnCl2', 'Na2Si2O5', 'AgI-AgPO3',
    'CdGeAs2', 'CdGeP2', 'Zr0.53Ba0.20La0.04Al0.03Na0.20F2.93',
    'Zr41.2Ti13.8Cu12.5Ni10Be22.5', 'Pd40Cu30Ni10P20', 'Zr55Cu35Al10',
  ],
  moderate: [
    'S', 'P', 'As', 'B', 'H2O', 'Li3PS4', 'Na3PS4', 'Li7P3S11', 'Li10GeP2S12',
    'CuI-Cu2O-MoO3', 'InP', 'GaAs', 'ZnSnAs2', 'BP', 'BAs', 'WO3-4TeO2',
    'BaTi2O5', '12CaO-7Al2O3', 'InGaZnO4', 'Fe80B20', 'Cu50Zr50', 'Au75Si25',
  ],
  poor: [
    'Te', 'Sb', 'TiO2', 'ZrO2', 'HfO2', 'SnO2', 'Ta2O5', 'Nb2O5', 'MoO3',
    'WO3', 'V2O5', 'Al2O3', 'OsO2', 'MoS2', 'Bi2Se3', 'Bi2Te3', 'Sb2Te3',
    'LaF3', 'ZrF4', 'CdF2', 'ZnF2', 'NaCl', 'CaTiO3', 'BaTiO3', 'Al',
    'Cu60Ni20Al20', 'FeSi', 'Fe1Si99',
  ],
};
const calcInput = byId.get('calcFormulaInput');
const calcOut = byId.get('calcResultsCard');
for (const [expCls, formulas] of Object.entries(calcChecks)) {
  for (const f of formulas) {
    calcInput.value = f;
    context.runFormulaCalculator();
    const m = calcOut.innerHTML.match(/class="calc-status-banner (optimal|moderate|poor)"/);
    assert(m, `Missing calc-status-banner for ${f}`);
    assert.strictEqual(m[1], expCls, `Formula ${f}: expected ${expCls}, got ${m[1]}`);
    if (f === 'ZrO2' || f === 'Ta2O5') {
      const rMatch = calcOut.innerHTML.match(/Mean Coord\. &lang;r&rang;<\/div><div class="m-val"[^>]*>([0-9.]+)<\/div>/);
      assert(rMatch, `Missing <r> readout for ${f}`);
      const rVal = Number(rMatch[1]);
      assert(rVal > 3.0, `Expected <r> > 3.0 for ${f}, got ${rVal}`);
    }
  }
}

// 2. View 2: renderAdvantagesView() lower-is-better bar ordering
context.switchMainView('advantages');
const advHtml = byId.get('advCardsGrid').innerHTML;
const advLowerBenchmarks = context.window.AMORPHOUS_DATA.amorphous_advantage_benchmarks.benchmarks.filter(
  b => b.better_direction === 'lower'
);
assert.strictEqual(advLowerBenchmarks.length, 6, 'Expected 6 lower-is-better benchmarks');
const cardMatches = advHtml.split('<article class="adv-card"').slice(1);
let lowerBarChecks = 0;
for (const card of cardMatches) {
  if (card.includes('Lower is better (inverse bar)')) {
    const widths = [...card.matchAll(/class="adv-bar-fill" style="width:([0-9.]+)%/g)].map(m => Number(m[1]));
    assert.strictEqual(widths.length, 2, 'Expected 2 bar widths on advantage card');
    assert(widths[0] > widths[1], `Lower-is-better card must have amorphous width (${widths[0]}) > crystal (${widths[1]})`);
    lowerBarChecks += 1;
  }
}
assert.strictEqual(lowerBarChecks, 6, 'Expected 6 lower-is-better cards rendered');
context.switchMainView('ptable');

// 3. Composable Multi-Select Filters & Export
function csvRowsCount(csvText) {
  const lines = csvText.replace(/^\uFEFF/, '').trim().split('\n');
  return lines.slice(1);
}
context.setQuickFilter('class:Oxide');
context.setQuickFilter('class:Chalcogenide');
context.exportCatalogCSV();
assert.strictEqual(csvRowsCount(lastDownload.content).length, 129, 'Oxide + Chalcogenide must export 129 rows');

context.setQuickFilter('all');
context.setQuickFilter('class:Oxide');
context.setQuickFilter('tet');
context.exportCatalogCSV();
assert.strictEqual(csvRowsCount(lastDownload.content).length, 74, 'Oxide + tet must export 74 rows');

context.setQuickFilter('all');
context.setQuickFilter('tet');
context.exportCatalogCSV();
const tetRows = csvRowsCount(lastDownload.content);
assert.strictEqual(tetRows.length, 133, 'tet filter must export 133 rows');
assert(!tetRows.some(r => r.includes(',"Metallic Glass",')), 'tet filter must export 0 Metallic Glass rows');
context.setQuickFilter('all');

// 4. DOI & Author Search
const siCell = byId.get('el-cell-14');
const oCell = byId.get('el-cell-8');
const auCell = byId.get('el-cell-79');
for (const query of ['10.1107/s0021889869006868', 'Mozzi']) {
  context.handleSearch(query);
  assert(!siCell.classList.contains('dimmed'), `Si must stay undimmed for search '${query}'`);
  assert(!oCell.classList.contains('dimmed'), `O must stay undimmed for search '${query}'`);
  assert(auCell.classList.contains('dimmed'), `Au must be dimmed for search '${query}'`);
}
context.handleSearch('');

// 5. WebGL Disposal & Cross-View Drawer Lifecycle
context.openDrawer('Si');
assert(renderCount >= 1, 'openDrawer("Si") must call renderer.render');
assert.strictEqual(activeRafIds.size, 1, 'openDrawer("Si") must schedule rAF');

context.switchTab('systems');
assert.strictEqual(activeRafIds.size, 0, 'switchTab("systems") must cancel rAF');
assert(rafCancelledCount >= 1, 'switchTab("systems") must increment rafCancelledCount');

const prevDispose = disposeCount;
const prevLoss = forceContextLossCount;
context.closeDrawer();
assert.strictEqual(disposeCount, prevDispose + 1, 'closeDrawer() must call renderer.dispose()');
assert.strictEqual(forceContextLossCount, prevLoss + 1, 'closeDrawer() must call forceContextLoss()');

// Reopen while #pane-systems is still selected -> zero hidden rAF spin
const prevScheduled = rafScheduledCount;
context.openDrawer('Si');
assert.strictEqual(activeRafIds.size, 0, 'Reopening drawer on #pane-systems must keep rAF unscheduled');
assert.strictEqual(rafScheduledCount, prevScheduled, 'No hidden rAF should be scheduled');

// Switching to calculator view disposes cleanly; reopening & switchTab('overview') schedules rAF cleanly
context.switchMainView('calculator');
assert.strictEqual(activeRafIds.size, 0, 'switchMainView("calculator") must keep rAF unscheduled');
context.openDrawer('Si');
context.switchTab('overview');
flushShortTimers();
assert.strictEqual(activeRafIds.size, 1, 'switchTab("overview") must schedule rAF cleanly');
context.closeDrawer();
assert.strictEqual(activeRafIds.size, 0, 'Final closeDrawer() must cancel rAF');

// 6. Wave P3 Hardening Regressions (XSS, 8 crystal cells, rc_provenance, View 3 edge cases, MnSi G_N(r), advisory flags)
// 6a. Periodic-table tiles with curve audit badge (Ta, Fe, Co, B)
const auditZ = [73, 26, 27, 5];
for (const z of auditZ) {
  const c = byId.get(`el-cell-${z}`);
  assert(c && c.innerHTML.includes('el-audit-badge'), `Element Z=${z} tile must display el-audit-badge`);
}
const nonAuditSi = byId.get('el-cell-14');
assert(!nonAuditSi.innerHTML.includes('el-audit-badge'), 'Si tile must not display el-audit-badge');

// 6b. setColorMode dropdown sync
const colorSel = context.document.getElementById('colorModeSelect');
context.setColorMode('tg');
assert.strictEqual(colorSel.value, 'tg', 'setColorMode must sync #colorModeSelect');
context.setColorMode('role');
assert.strictEqual(colorSel.value, 'role', 'setColorMode("role") must restore default #colorModeSelect');

// 6c. systemsToCSV appends rc_provenance as final header column
context.exportCatalogCSV();
const csvHeaderCols = lastDownload.content.replace(/^\uFEFF/, '').trim().split('\n')[0].split(',');
assert.strictEqual(csvHeaderCols[csvHeaderCols.length - 1], 'rc_provenance', 'CSV must append rc_provenance as final column');

// 6d. View 3 malformed formula parser rejection & physics edge-case overrides + lowercase delta/Delta chi
const p3BadFormulas = ['-SiO2', 'SiO2-', 'SiO2--B2O3', '0SiO2', 'Si0O2', 'Ca(AlO2)0', 'Si()', 'Ca(AlO2]', 'Si..2O'];
for (const badF of p3BadFormulas) {
  calcInput.value = badF;
  context.runFormulaCalculator();
  assert(calcOut.innerHTML.includes('Parse Error'), `Malformed formula '${badF}' must return Parse Error`);
}
const p3EdgePoor = ['Ar', 'Xe', 'Pu', 'Po', 'N2', 'Cl2', 'Na', 'NaK'];
for (const pf of p3EdgePoor) {
  calcInput.value = pf;
  context.runFormulaCalculator();
  assert(calcOut.innerHTML.includes('class="calc-status-banner poor"'), `Edge-case formula '${pf}' must classify as poor`);
}
calcInput.value = 'Zr41.2Ti13.8Cu12.5Ni10Be22.5';
context.runFormulaCalculator();
assert(calcOut.innerHTML.includes('text-transform:none;">&delta;'), 'BMG card must keep lowercase delta');
assert(calcOut.innerHTML.includes('text-transform:none;">&Delta;&chi;'), 'BMG card must keep lowercase Delta chi');

// 6e. MnSi null-matrix G_N(r) baseline (neutron probe) & Ta5.5Fe20Co43B31.5 drawer advisory banners
context.openDrawer('Mn');
context.inspectSystemStructure('MnSi');
context.setStructureProbe('neutron');
const mnPlots = byId.get('structPlotsContainer').innerHTML;
assert(
  mnPlots.includes('Differential Pair Correlation <em>G<sub>N</sub>(r)'),
  'MnSi neutron probe must render Differential Pair Correlation G_N(r) heading in structPlotsContainer'
);
assert(
  mnPlots.includes('G_N(r) [Neutron, null-matrix]'),
  'MnSi neutron probe must label y-axis as G_N(r) [Neutron, null-matrix]'
);
const mnSvgs = [...mnPlots.matchAll(/<svg[^>]*class="sro-svg"[^>]*>[\s\S]*?<\/svg>/g)].map(m => m[0]);
assert(mnSvgs.length >= 2, `Expected at least 2 sro-svg plots for MnSi, got ${mnSvgs.length}`);
const mnGrSvg = mnSvgs[1];
const zeroLineM = mnGrSvg.match(/<line[^>]*y1="([0-9.]+)"[^>]*stroke="#64748B"/);
const baseLineM = mnGrSvg.match(/<line[^>]*y1="([0-9.]+)"[^>]*stroke="#94A3B8"[^>]*stroke-dasharray="4,3"/);
assert(zeroLineM && baseLineM, 'MnSi G_N(r) SVG must contain both zero reference line and dashed hBaseline line');
assert.strictEqual(
  baseLineM[1],
  zeroLineM[1],
  `MnSi null-matrix G_N(r) dashed baseline y=${baseLineM[1]} must equal zero-line y=${zeroLineM[1]}`
);
context.setStructureProbe('xray');

context.openDrawer('Ta');
context.inspectSystemStructure('Ta5.5Fe20Co43B31.5');
const taTab2Html = byId.get('drawerSystemsList').innerHTML;
const taTab3Html = byId.get('structPlotsContainer').innerHTML;
assert(taTab2Html.includes('Curve Audit Advisory:'), 'Ta5.5Fe20Co43B31.5 must render Curve Audit Advisory banner in Tab 2');
assert(taTab3Html.includes('Curve Audit Advisory Flag'), 'Ta5.5Fe20Co43B31.5 must render Curve Audit Advisory Flag banner in Tab 3');

// 6f. 8 distinct 2D SVG crystal unit cells across the 8 white-element crystal structures
const savedTHREE = context.THREE;
context.THREE = undefined;
const white8 = ['Po', 'Fr', 'Ne', 'He', 'Pm', 'Pa', 'Np', 'Pu'];
const svgSigs = new Set();
for (const sym of white8) {
  const ch = byId.get('canvasHolder');
  if (ch) ch.innerHTML = '';
  context.openDrawer(sym);
  context.switchTab('overview');
  flushShortTimers();
  const h = (byId.get('canvasHolder') || {}).innerHTML || '';
  assert(h.includes('2D SVG'), `2D SVG fallback must render for white element ${sym}`);
  const norm = h
    .replace(new RegExp(sym, 'g'), 'XX')
    .replace(/2D SVG \([^)]+\)/, '')
    .replace(/<text x="200" y="240"[^>]*>[^<]*<\/text>/, '');
  svgSigs.add(norm);
}
context.THREE = savedTHREE;
assert.strictEqual(svgSigs.size, 8, `Expected 8 distinct white-element 2D SVG crystal unit cells, got ${svgSigs.size}`);

// 6g. Unified 3-tier Data Provenance badges (Real Data / Reconstruction / Model Estimate)
assert(html.includes('id="provenanceKeyBar"'), 'index.html must include top-level Data Provenance Key bar');
assert(html.includes('dp-real') && html.includes('dp-recon') && html.includes('dp-model'), 'index.html must define 3-tier provenance pills');
context.setColorMode('rc');
const hmRc = (byId.get('heatmapLegendBar') || {}).innerHTML || '';
assert(hmRc.includes('Real Data') && hmRc.includes('Model Estimate'), 'Rc heatmap legend must distinguish Real Data vs Model Estimate');
context.setColorMode('score');
const hmScore = (byId.get('heatmapLegendBar') || {}).innerHTML || '';
assert(hmScore.includes('Model Estimate'), 'Induction Score heatmap legend must be tagged Model Estimate');
context.setColorMode('role');

context.openDrawer('Si');
const siSc = (byId.get('overviewScorecard') || {}).innerHTML || '';
assert(siSc.includes('dp-real') && siSc.includes('dp-model'), 'Element scorecard must tag Real Data and Model Estimate metrics');
const siSys = (byId.get('drawerSystemsList') || {}).innerHTML || '';
assert(siSys.includes('Real Data') && siSys.includes('Reconstruction'), 'Tab 2 system cards must tag Real Data and Reconstruction');
context.inspectSystemStructure('SiO2');
const siPlots = (byId.get('structPlotsContainer') || {}).innerHTML || '';
assert(siPlots.includes('dp-recon') && siPlots.includes('Reconstruction'), 'Tab 3 S(Q)/g(r)/P(theta) plots must tag Reconstruction');

context.closeDrawer();
"""
        proc = subprocess.run(
            ["node", "-e", js_harness],
            cwd=str(ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(
            proc.returncode,
            0,
            f"Node.js Gate 4 runtime harness failed (exit {proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}",
        )


if __name__ == "__main__":
    unittest.main()

