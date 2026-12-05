#!/usr/bin/env python3
"""
build_interactive_table.py

Reads `data/amorphous_periodic_table_118.json` and compiles a self-contained,
publication-grade interactive web application (`index.html`) modeled after
`mag_periodic_table/build_interactive_table.py`.

Visual & Scientific Features:
- Full Cell Coloring (50 elements): Elements that make amorphous phase formation possible
  (Network Formers & Intermediates across Oxide, Chalcogenide, Covalent, Halide, and Metallic glasses).
- Diagonal 50/50 Half-Split Cell Coloring (28 elements): Elements that participate in
  reported amorphous systems as Network Modifiers, Charge Compensators, or BMG Cages.
- Uncolored / White Cells (40 elements): Elements with zero verified inorganic amorphous
  systems in `amorphous_materials.db`.
- 3 Interactive Views:
  1. Periodic Table (Interactive Box 1 & Box 2, Composable Multi-Select Filters, Quantitative Heatmaps)
  2. Crystal vs. Amorphous Advantages Explorer (FOM bars & scale/direction indicators)
  3. Formula Amorphizability Calculator (Phillips-Thorpe CRN & Inoue-Egami BMG physics)
- Slide-Out Element Inspection Drawer with 3 tabs:
  1. Overview, Interactive Three.js 3D WebGL Local Coordination Viewer & GFA Scorecard
  2. Verified Amorphous Systems (`amorphous_materials.db`) with clickable DOIs & synthesis regimes
  3. Structure: Diffraction S(Q), Radial/Partial Distribution g(r), Bond Angles & Ring/Voronoi Topology
"""

import argparse
import copy
import json
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_JSON = SCRIPT_DIR / "data" / "amorphous_periodic_table_118.json"
DEFAULT_HTML = SCRIPT_DIR / "index.html"


HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Interactive Amorphous Periodic Table — 118 Elements &amp; __TOTAL_SYS__ Verified Systems</title>
<script src="https://cdnjs.cloudflare.com/ajax/libs/three.js/r128/three.min.js"></script>
<script src="https://cdn.jsdelivr.net/npm/three@0.128.0/examples/js/controls/OrbitControls.js"></script>
<style>
  :root {
    --bg-main: #F8FAFC;
    --card-bg: #FFFFFF;
    --text-dark: #0F172A;
    --text-muted: #475569;
    --text-light: #94A3B8;
    --border-subtle: #CBD5E1;
    --accent-blue: #0369A1;
    --accent-indigo: #4F46E5;
    --tet-diamond: #0F172A;

    /* Category Palette */
    --cat-tet-former: #7EC8E3;
    --cat-tet-former-b: #0284C7;
    --cat-anion-former: #A7F3D0;
    --cat-anion-former-b: #059669;
    --cat-cond-tet: #C4B5FD;
    --cat-cond-tet-b: #7C3AED;
    --cat-poly-interm: #FDE68A;
    --cat-poly-interm-b: #D97706;
    --cat-bmg-interm: #FDBA74;
    --cat-bmg-interm-b: #EA580C;
    --cat-modifier: #F9A8D4;
    --cat-modifier-b: #DB2777;
    --cat-unreported: #FFFFFF;
    --cat-unreported-b: #CBD5E1;
  }

  * {
    box-sizing: border-box;
    margin: 0;
    padding: 0;
  }

  body {
    background-color: var(--bg-main);
    color: var(--text-dark);
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
    padding: 16px 22px 32px;
    min-height: 100vh;
    overflow-x: auto;
  }

  .app-container {
    width: 100%;
    max-width: 1760px;
    margin: 0 auto;
    position: relative;
  }

  /* 3-VIEW TOP NAVIGATION BAR */
  .view-nav {
    display: flex;
    align-items: center;
    gap: 8px;
    flex-wrap: wrap;
    margin-bottom: 12px;
    background: #FFFFFF;
    border: 1px solid #CBD5E1;
    border-radius: 10px;
    padding: 6px 10px;
    box-shadow: 0 1px 3px rgba(15, 23, 42, 0.04);
  }
  .view-tab {
    border: 1px solid transparent;
    background: #F8FAFC;
    color: var(--text-muted);
    font-size: 12.5px;
    font-weight: 800;
    padding: 7px 14px;
    border-radius: 7px;
    cursor: pointer;
    transition: all 0.15s ease;
    display: inline-flex;
    align-items: center;
    gap: 6px;
  }
  .view-tab:hover {
    background: #E2E8F0;
    color: var(--text-dark);
  }
  .view-tab.active {
    background: linear-gradient(135deg, #0F172A 0%, #1E293B 100%);
    color: #FFFFFF;
    border-color: #0F172A;
    box-shadow: 0 2px 6px rgba(15, 23, 42, 0.16);
  }
  .main-view {
    display: none;
  }
  .main-view.active {
    display: block;
  }

  /* HEADER & KPI BAR */
  .top-header {
    display: flex;
    justify-content: space-between;
    align-items: flex-end;
    flex-wrap: wrap;
    gap: 14px;
    margin-bottom: 14px;
    padding-bottom: 12px;
    border-bottom: 1px solid #E2E8F0;
  }

  .title-group h1 {
    font-size: 30px;
    font-weight: 900;
    letter-spacing: -0.6px;
    color: var(--text-dark);
    line-height: 1.1;
  }

  .title-group p {
    font-size: 13.5px;
    font-weight: 600;
    color: var(--text-muted);
    margin-top: 4px;
  }

  .kpi-strip {
    display: flex;
    gap: 8px;
    flex-wrap: wrap;
  }

  .kpi-pill {
    background: #FFFFFF;
    border: 1px solid #CBD5E1;
    border-radius: 8px;
    padding: 6px 11px;
    display: flex;
    flex-direction: column;
    align-items: flex-start;
    cursor: pointer;
    transition: all 0.15s ease;
    box-shadow: 0 1px 2px rgba(15, 23, 42, 0.04);
  }
  .kpi-pill:hover {
    border-color: var(--accent-blue);
    transform: translateY(-1px);
  }
  .kpi-pill.active-filter {
    border-color: var(--accent-blue);
    background: #F0F9FF;
    box-shadow: 0 0 0 2px rgba(2, 132, 199, 0.18);
  }
  .kpi-pill .kpi-val {
    font-size: 15px;
    font-weight: 900;
    color: var(--text-dark);
    display: flex;
    align-items: center;
    gap: 5px;
  }
  .kpi-pill .kpi-lbl {
    font-size: 10.5px;
    font-weight: 700;
    color: var(--text-muted);
    text-transform: uppercase;
    letter-spacing: 0.3px;
  }

  /* TOOLBAR: SEARCH, FILTERS & HEATMAP MODE */
  .toolbar {
    display: flex;
    justify-content: space-between;
    align-items: center;
    flex-wrap: wrap;
    gap: 10px;
    background: #FFFFFF;
    border: 1px solid #CBD5E1;
    border-radius: 10px;
    padding: 9px 13px;
    margin-bottom: 14px;
    box-shadow: 0 1px 3px rgba(15, 23, 42, 0.04);
  }

  .filter-group {
    display: flex;
    align-items: center;
    gap: 6px;
    flex-wrap: wrap;
  }

  .toolbar-label {
    font-size: 11px;
    font-weight: 800;
    color: var(--text-muted);
    text-transform: uppercase;
    letter-spacing: 0.4px;
    margin-right: 2px;
  }

  .filter-btn {
    border: 1px solid #CBD5E1;
    background: #F8FAFC;
    color: var(--text-dark);
    font-size: 11.5px;
    font-weight: 700;
    padding: 5px 10px;
    border-radius: 6px;
    cursor: pointer;
    transition: all 0.14s ease;
    display: inline-flex;
    align-items: center;
    gap: 5px;
  }
  .filter-btn:hover {
    background: #E2E8F0;
  }
  .filter-btn.active {
    background: #0F172A;
    color: #FFFFFF;
    border-color: #0F172A;
  }

  .toolbar-right {
    display: flex;
    align-items: center;
    gap: 10px;
    flex-wrap: wrap;
  }

  .mode-select {
    font-size: 12px;
    font-weight: 700;
    color: var(--text-dark);
    background: #F8FAFC;
    border: 1px solid #CBD5E1;
    border-radius: 6px;
    padding: 5px 9px;
    cursor: pointer;
  }

  .search-wrap {
    position: relative;
    display: flex;
    align-items: center;
  }
  .search-input {
    width: 265px;
    font-size: 12px;
    font-weight: 600;
    padding: 6px 26px 6px 10px;
    border: 1px solid #CBD5E1;
    border-radius: 6px;
    background: #F8FAFC;
    color: var(--text-dark);
    outline: none;
    transition: border-color 0.15s;
  }
  .search-input:focus {
    border-color: var(--accent-blue);
    background: #FFFFFF;
  }
  .search-clear {
    position: absolute;
    right: 7px;
    font-size: 13px;
    color: var(--text-muted);
    cursor: pointer;
    display: none;
    background: none;
    border: none;
    font-weight: 800;
  }

  /* PERIODIC TABLE 18-COLUMN GRID */
  .ptable-scroll-wrap {
    width: 100%;
    overflow-x: auto;
    padding-bottom: 6px;
    -webkit-overflow-scrolling: touch;
  }
  .ptable-grid {
    min-width: 1280px;
    display: grid;
    grid-template-columns: 32px repeat(18, minmax(66px, 1fr));
    grid-template-rows: 22px repeat(7, 74px) 18px repeat(2, 74px);
    gap: 5px;
    position: relative;
    user-select: none;
  }

  .group-label {
    display: flex;
    align-items: flex-end;
    justify-content: center;
    font-size: 12.5px;
    font-weight: 800;
    color: #475569;
    padding-bottom: 3px;
  }

  .period-label {
    display: flex;
    align-items: center;
    justify-content: center;
    font-size: 13px;
    font-weight: 800;
    color: #475569;
  }

  .series-row-label {
    grid-column: 2 / 4;
    display: flex;
    flex-direction: column;
    justify-content: center;
    align-items: flex-end;
    padding-right: 8px;
    font-size: 11.5px;
    font-weight: 800;
    color: var(--text-dark);
    text-align: right;
    line-height: 1.2;
  }

  /* ELEMENT CELL */
  .el-cell {
    position: relative;
    border-width: 1.8px;
    border-style: solid;
    border-radius: 5px;
    padding: 3px 4px;
    display: flex;
    flex-direction: column;
    justify-content: space-between;
    cursor: pointer;
    transition: transform 0.14s cubic-bezier(0.16, 1, 0.3, 1), box-shadow 0.14s ease, opacity 0.18s ease;
    overflow: hidden;
    background: #FFFFFF;
  }

  /* FULL FILL: Makes amorphous phase possible */
  .el-cell.fill-full {
    background: var(--cell-bg);
    border-color: var(--cell-border);
  }

  /* DIAGONAL 50/50 HALF FILL: Part of reported amorphous systems */
  .el-cell.fill-half {
    background: linear-gradient(
      135deg,
      var(--cell-bg) 0%,
      var(--cell-bg) 49.0%,
      var(--cell-border) 49.3%,
      var(--cell-border) 50.7%,
      #FFFFFF 51.0%,
      #FFFFFF 100%
    );
    border-color: var(--cell-border);
  }

  /* UNCOLORED: Unreported in inorganic amorphous catalog */
  .el-cell.fill-none {
    background: #FFFFFF;
    border-color: #CBD5E1;
    color: #64748B;
  }

  /* Radioactive Diagonal Hatching Overlay */
  .el-cell.radioactive::before {
    content: "";
    position: absolute;
    inset: 0;
    background: repeating-linear-gradient(
      -45deg,
      rgba(15, 23, 42, 0.24),
      rgba(15, 23, 42, 0.24) 2px,
      transparent 2px,
      transparent 6px
    );
    pointer-events: none;
    z-index: 1;
  }

  .el-cell:hover {
    transform: scale(1.13);
    z-index: 30;
    box-shadow: 0 8px 20px rgba(15, 23, 42, 0.20);
  }

  .el-cell:focus-visible,
  .kpi-pill:focus-visible,
  .sample-cell:focus-visible,
  .fm-row:focus-visible,
  .legend-item:focus-visible,
  .legend-footer:focus-visible,
  .partner-chip:focus-visible,
  .filter-btn:focus-visible,
  .view-tab:focus-visible,
  .drawer-tab:focus-visible,
  .cooc-sys-pill:focus-visible,
  .guide-btn:focus-visible,
  .export-btn:focus-visible,
  .v-btn:focus-visible {
    outline: 2.5px solid #0284C7;
    outline-offset: 2px;
  }

  .el-cell.selected {
    outline: 3px solid #0F172A;
    outline-offset: 1px;
    z-index: 25;
    box-shadow: 0 6px 16px rgba(15, 23, 42, 0.24);
  }

  .el-cell.dimmed {
    opacity: 0.16;
    filter: grayscale(70%);
  }

  .el-top {
    display: flex;
    justify-content: space-between;
    align-items: flex-start;
    font-size: 10.5px;
    font-weight: 800;
    line-height: 1;
    z-index: 2;
  }

  .el-z {
    color: inherit;
  }

  .el-tet-badge {
    color: #0F172A;
    font-size: 11px;
    line-height: 1;
    text-shadow: 0 0 2px #FFFFFF, 0 0 3px #FFFFFF;
  }

  .el-sym {
    font-size: 20px;
    font-weight: 900;
    text-align: center;
    line-height: 1.05;
    letter-spacing: -0.4px;
    z-index: 2;
    text-shadow: 0 0 3px rgba(255, 255, 255, 0.85);
  }

  .el-role {
    font-size: 8.8px;
    font-weight: 700;
    text-align: center;
    color: #0F172A;
    white-space: nowrap;
    overflow: hidden;
    text-overflow: ellipsis;
    line-height: 1.05;
    z-index: 2;
    text-shadow: 0 0 3px rgba(255, 255, 255, 0.9);
  }
  .el-cell.fill-none .el-role {
    color: #64748B;
    font-weight: 600;
  }

  .el-metric {
    font-size: 9px;
    font-weight: 800;
    text-align: center;
    color: #0F172A;
    white-space: nowrap;
    line-height: 1.05;
    z-index: 2;
    text-shadow: 0 0 3px rgba(255, 255, 255, 0.95);
  }
  .el-cell.fill-none .el-metric {
    color: #64748B;
    font-weight: 600;
  }

  /* PLACEHOLDER CELLS (57-71 & 89-103) */
  .placeholder-cell {
    border: 1.5px dashed #94A3B8;
    border-radius: 5px;
    background: #F1F5F9;
    display: flex;
    flex-direction: column;
    align-items: center;
    justify-content: center;
    font-size: 11px;
    font-weight: 800;
    color: #475569;
    line-height: 1.25;
  }
  .placeholder-cell span {
    font-size: 10px;
    font-weight: 600;
    color: #475569;
  }

  /* BOX 1 & BOX 2 IN THE TOP PERIODIC TABLE GAP (COLS 4..13, ROWS 2..4) */
  .info-box {
    background: #FFFFFF;
    border: 1.5px solid #CBD5E1;
    border-radius: 9px;
    padding: 8px 11px;
    box-shadow: 0 2px 5px rgba(15, 23, 42, 0.04);
    display: flex;
    flex-direction: column;
    justify-content: space-between;
    overflow: hidden;
    z-index: 5;
  }

  .box1-container {
    grid-column: 4 / 9;
    grid-row: 2 / 5;
  }

  .box2-container {
    grid-column: 9 / 14;
    grid-row: 2 / 5;
  }

  .box-header {
    font-size: 11px;
    font-weight: 900;
    color: var(--text-dark);
    letter-spacing: 0.3px;
    text-transform: uppercase;
    border-bottom: 1px solid #E2E8F0;
    padding-bottom: 3px;
    margin-bottom: 4px;
    display: flex;
    justify-content: space-between;
    align-items: center;
  }

  .box1-top {
    display: flex;
    align-items: center;
    gap: 10px;
  }

  .sample-cell {
    width: 86px;
    height: 94px;
    background: var(--cat-tet-former);
    border: 2px solid var(--cat-tet-former-b);
    border-radius: 6px;
    padding: 5px 6px;
    display: flex;
    flex-direction: column;
    justify-content: space-between;
    flex-shrink: 0;
    cursor: pointer;
    box-shadow: 0 2px 6px rgba(2, 132, 199, 0.16);
    transition: transform 0.15s ease;
  }
  .sample-cell:hover {
    transform: scale(1.04);
  }

  .sample-cell .sc-top {
    display: flex;
    justify-content: space-between;
    font-size: 12px;
    font-weight: 800;
  }
  .sample-cell .sc-sym {
    font-size: 26px;
    font-weight: 900;
    text-align: center;
    line-height: 1;
  }
  .sample-cell .sc-role {
    font-size: 10px;
    font-weight: 700;
    text-align: center;
    color: #334155;
  }
  .sample-cell .sc-metric {
    font-size: 10.5px;
    font-weight: 800;
    text-align: center;
  }

  .sample-callouts {
    display: flex;
    flex-direction: column;
    gap: 3px;
    font-size: 10.5px;
    font-weight: 700;
    color: var(--text-dark);
  }
  .sample-callouts div {
    display: flex;
    align-items: center;
    gap: 5px;
  }
  .callout-dot {
    width: 6px;
    height: 6px;
    border-radius: 50%;
    background: var(--accent-blue);
    flex-shrink: 0;
  }

  .fill-mode-key {
    display: flex;
    flex-direction: column;
    gap: 4px;
    border-top: 1px solid #E2E8F0;
    padding-top: 5px;
    margin-top: 4px;
  }

  .fm-row {
    display: flex;
    align-items: center;
    gap: 7px;
    font-size: 10px;
    font-weight: 700;
    color: var(--text-dark);
    cursor: pointer;
    padding: 2px 4px;
    border-radius: 4px;
    transition: background 0.12s;
  }
  .fm-row:hover {
    background: #F1F5F9;
  }

  .fm-swatch {
    width: 22px;
    height: 14px;
    border-radius: 3px;
    flex-shrink: 0;
    border: 1.5px solid #0284C7;
  }
  .fm-swatch.full {
    background: #7EC8E3;
    border-color: #0284C7;
  }
  .fm-swatch.half {
    background: linear-gradient(135deg, #F9A8D4 0%, #F9A8D4 49%, #DB2777 50%, #FFFFFF 51%, #FFFFFF 100%);
    border-color: #DB2777;
  }
  .fm-swatch.none {
    background: #FFFFFF;
    border-color: #CBD5E1;
  }
  .fm-swatch.radioactive-swatch {
    background: repeating-linear-gradient(
      -45deg,
      rgba(15, 23, 42, 0.24),
      rgba(15, 23, 42, 0.24) 2px,
      #F8FAFC 2px,
      #F8FAFC 5px
    );
    border-color: #475569;
    width: 18px;
    height: 12px;
  }

  /* BOX 2: LEGEND */
  .legend-grid {
    display: flex;
    flex-direction: column;
    gap: 3.5px;
  }

  .legend-item {
    display: flex;
    align-items: center;
    gap: 7px;
    padding: 2px 5px;
    border-radius: 4px;
    cursor: pointer;
    transition: background 0.12s ease;
  }
  .legend-item:hover {
    background: #F1F5F9;
  }
  .legend-item.active {
    background: #E0F2FE;
    outline: 1px solid #0284C7;
  }

  .legend-swatch {
    width: 22px;
    height: 15px;
    border-radius: 3px;
    border-width: 1.5px;
    border-style: solid;
    flex-shrink: 0;
  }
  .legend-swatch.half-swatch {
    background: linear-gradient(135deg, #F9A8D4 0%, #F9A8D4 49%, #DB2777 50%, #FFFFFF 51%, #FFFFFF 100%) !important;
  }

  .legend-text {
    display: flex;
    flex-direction: column;
    line-height: 1.15;
    overflow: hidden;
  }
  .legend-title {
    font-size: 10.2px;
    font-weight: 800;
    color: var(--text-dark);
    white-space: nowrap;
    overflow: hidden;
    text-overflow: ellipsis;
  }
  .legend-desc {
    font-size: 8.9px;
    font-weight: 600;
    color: var(--text-muted);
    white-space: nowrap;
    overflow: hidden;
    text-overflow: ellipsis;
  }

  .legend-footer {
    border-top: 1px solid #E2E8F0;
    padding-top: 3px;
    font-size: 9.6px;
    font-weight: 800;
    color: var(--text-dark);
    display: flex;
    align-items: center;
    justify-content: space-between;
    cursor: pointer;
  }
  .legend-footer:hover {
    color: var(--accent-blue);
  }

  /* FOOTNOTE */
  .footer-notes {
    margin-top: 16px;
    padding: 12px 16px;
    background: #FFFFFF;
    border: 1px solid #CBD5E1;
    border-radius: 8px;
    font-size: 11.5px;
    color: var(--text-muted);
    line-height: 1.5;
  }
  .footer-notes strong {
    color: var(--text-dark);
  }

  /* SLIDE-OUT INSPECTION DRAWER */
  .drawer-backdrop {
    position: fixed;
    inset: 0;
    background: rgba(15, 23, 42, 0.35);
    backdrop-filter: blur(2px);
    z-index: 100;
    display: none;
    opacity: 0;
    transition: opacity 0.2s ease;
  }
  .drawer-backdrop.open {
    display: block;
    opacity: 1;
  }

  .inspection-drawer {
    position: fixed;
    top: 0;
    right: -700px;
    width: 660px;
    max-width: 94vw;
    height: 100vh;
    background: #FFFFFF;
    box-shadow: -8px 0 30px rgba(15, 23, 42, 0.22);
    z-index: 110;
    display: flex;
    flex-direction: column;
    transition: right 0.25s cubic-bezier(0.16, 1, 0.3, 1);
    border-left: 1px solid #CBD5E1;
  }
  .inspection-drawer.open {
    right: 0;
  }

  .drawer-header {
    padding: 16px 20px;
    border-bottom: 1px solid #E2E8F0;
    display: flex;
    justify-content: space-between;
    align-items: flex-start;
    gap: 14px;
    background: #F8FAFC;
  }

  .drawer-el-head {
    display: flex;
    align-items: center;
    gap: 14px;
  }

  .drawer-el-badge {
    width: 68px;
    height: 74px;
    border-radius: 8px;
    border: 2.5px solid #0284C7;
    display: flex;
    flex-direction: column;
    justify-content: space-between;
    padding: 4px 6px;
    flex-shrink: 0;
    box-shadow: 0 3px 8px rgba(15, 23, 42, 0.12);
  }
  .drawer-el-badge.fill-half {
    background: linear-gradient(
      135deg,
      var(--cell-bg) 0%,
      var(--cell-bg) 49%,
      var(--cell-border) 50%,
      #FFFFFF 51%,
      #FFFFFF 100%
    );
  }
  .drawer-el-badge .db-top {
    display: flex;
    justify-content: space-between;
    font-size: 11px;
    font-weight: 800;
  }
  .drawer-el-badge .db-sym {
    font-size: 25px;
    font-weight: 900;
    text-align: center;
    line-height: 1;
  }
  .drawer-el-badge .db-mass {
    font-size: 9.5px;
    font-weight: 700;
    text-align: center;
    color: #334155;
  }

  .drawer-title-meta h2 {
    font-size: 22px;
    font-weight: 900;
    color: var(--text-dark);
    display: flex;
    align-items: center;
    gap: 8px;
    flex-wrap: wrap;
  }

  .fill-mode-tag {
    font-size: 10.5px;
    font-weight: 800;
    padding: 2px 8px;
    border-radius: 999px;
    text-transform: uppercase;
    letter-spacing: 0.3px;
  }
  .fill-mode-tag.full {
    background: #E0F2FE;
    color: #0369A1;
    border: 1px solid #7DD3FC;
  }
  .fill-mode-tag.half {
    background: #FCE7F3;
    color: #BE185D;
    border: 1px solid #F9A8D4;
  }
  .fill-mode-tag.none {
    background: #F1F5F9;
    color: #475569;
    border: 1px solid #CBD5E1;
  }

  .drawer-subtitle {
    font-size: 12.5px;
    font-weight: 700;
    color: var(--text-muted);
    margin-top: 3px;
  }

  .drawer-close-btn {
    background: #FFFFFF;
    border: 1px solid #CBD5E1;
    border-radius: 6px;
    width: 32px;
    height: 32px;
    font-size: 18px;
    font-weight: 800;
    color: var(--text-muted);
    cursor: pointer;
    display: flex;
    align-items: center;
    justify-content: center;
  }
  .drawer-close-btn:hover {
    background: #F1F5F9;
    color: var(--text-dark);
  }

  /* DRAWER TABS */
  .drawer-tabs {
    display: flex;
    border-bottom: 1px solid #E2E8F0;
    background: #FFFFFF;
    padding: 0 16px;
    gap: 4px;
  }

  .drawer-tab {
    padding: 10px 12px;
    font-size: 12px;
    font-weight: 800;
    color: var(--text-muted);
    background: none;
    border: none;
    border-bottom: 2.5px solid transparent;
    cursor: pointer;
    transition: all 0.14s;
  }
  .drawer-tab:hover {
    color: var(--text-dark);
  }
  .drawer-tab.active {
    color: #0369A1;
    border-bottom-color: #0369A1;
  }

  .drawer-body {
    flex: 1;
    overflow-y: auto;
    padding: 16px 20px 28px;
  }

  .tab-pane {
    display: none;
  }
  .tab-pane.active {
    display: block;
  }

  /* 3D VIEWER CARD */
  .viewer-card {
    background: #0F172A;
    border-radius: 10px;
    overflow: hidden;
    margin-bottom: 16px;
    border: 1px solid #334155;
    color: #F8FAFC;
  }

  .viewer-header {
    padding: 10px 14px;
    background: rgba(30, 41, 59, 0.9);
    border-bottom: 1px solid #334155;
    display: flex;
    justify-content: space-between;
    align-items: center;
    gap: 8px;
    flex-wrap: wrap;
  }

  .viewer-title-block h3 {
    font-size: 13.5px;
    font-weight: 800;
    color: #38BDF8;
  }
  .viewer-title-block p {
    font-size: 11px;
    color: #CBD5E1;
    margin-top: 1px;
  }

  .viewer-controls {
    display: flex;
    gap: 5px;
  }

  .v-btn {
    background: #1E293B;
    border: 1px solid #475569;
    color: #E2E8F0;
    font-size: 10.5px;
    font-weight: 700;
    padding: 4px 8px;
    border-radius: 5px;
    cursor: pointer;
  }
  .v-btn:hover, .v-btn.active {
    background: #0369A1;
    border-color: #38BDF8;
    color: #FFFFFF;
  }

  .canvas-holder {
    width: 100%;
    height: 270px;
    position: relative;
    background: radial-gradient(circle at center, #1E293B 0%, #0F172A 100%);
  }

  .viewer-caption {
    padding: 9px 14px;
    font-size: 11.5px;
    color: #CBD5E1;
    background: rgba(15, 23, 42, 0.95);
    border-top: 1px solid #334155;
    line-height: 1.45;
  }
  .viewer-caption strong {
    color: #F8FAFC;
  }

  /* SCORECARD METRICS */
  .section-title {
    font-size: 12px;
    font-weight: 900;
    text-transform: uppercase;
    letter-spacing: 0.4px;
    color: var(--text-muted);
    margin: 14px 0 8px;
    border-bottom: 1px solid #E2E8F0;
    padding-bottom: 4px;
  }

  .metric-grid {
    display: grid;
    grid-template-columns: repeat(3, 1fr);
    gap: 8px;
    margin-bottom: 12px;
  }
  .metric-grid.cols-4 {
    grid-template-columns: repeat(4, 1fr);
  }

  .metric-box {
    background: #F8FAFC;
    border: 1px solid #E2E8F0;
    border-radius: 7px;
    padding: 8px 10px;
  }
  .metric-box .m-lbl {
    font-size: 10px;
    font-weight: 700;
    color: var(--text-muted);
    text-transform: uppercase;
  }
  .metric-box .m-val {
    font-size: 16px;
    font-weight: 900;
    color: var(--text-dark);
    margin-top: 2px;
  }
  .metric-box .m-sub {
    font-size: 10px;
    color: var(--text-muted);
    margin-top: 1px;
  }

  /* SYSTEMS TABLE */
  .sys-filter-bar {
    display: flex;
    justify-content: space-between;
    align-items: center;
    gap: 8px;
    margin-bottom: 10px;
  }
  .sys-search {
    flex: 1;
    padding: 6px 10px;
    font-size: 12px;
    border: 1px solid #CBD5E1;
    border-radius: 6px;
  }

  .sys-list {
    display: flex;
    flex-direction: column;
    gap: 8px;
  }

  .sys-card {
    background: #F8FAFC;
    border: 1px solid #CBD5E1;
    border-radius: 8px;
    padding: 10px 12px;
    transition: border-color 0.14s;
  }
  .sys-card:hover {
    border-color: var(--accent-blue);
    background: #FFFFFF;
  }

  .sys-card-top {
    display: flex;
    justify-content: space-between;
    align-items: center;
    gap: 8px;
    margin-bottom: 5px;
  }

  .sys-formula {
    font-size: 14px;
    font-weight: 900;
    color: var(--text-dark);
    display: flex;
    align-items: center;
    gap: 6px;
  }

  .class-badge {
    font-size: 10px;
    font-weight: 800;
    padding: 2px 7px;
    border-radius: 4px;
    background: #E2E8F0;
    color: #1E293B;
  }
  .class-badge.Oxide { background: #DBEAFE; color: #1E40AF; }
  .class-badge.Chalcogenide { background: #D1FAE5; color: #065F46; }
  .class-badge.Metallic { background: #FFEDD5; color: #9A3412; }
  .class-badge.Covalent { background: #EDE9FE; color: #5B21B6; }
  .class-badge.Halide { background: #FEF9C3; color: #854D0E; }

  .sys-meta {
    font-size: 11.5px;
    color: var(--text-muted);
    line-height: 1.45;
  }
  .sys-meta strong {
    color: var(--text-dark);
  }

  .doi-link {
    display: inline-block;
    margin-top: 4px;
    font-size: 11px;
    font-weight: 700;
    color: #0369A1;
    text-decoration: none;
  }
  .doi-link:hover {
    text-decoration: underline;
  }

  /* CO-OCCURRENCE CHIPS & TABLE */
  .partner-chips {
    display: flex;
    flex-wrap: wrap;
    gap: 6px;
    margin-bottom: 12px;
  }
  .partner-chip {
    background: #F1F5F9;
    border: 1px solid #CBD5E1;
    border-radius: 6px;
    padding: 5px 10px;
    font-size: 12px;
    font-weight: 800;
    color: var(--text-dark);
    cursor: pointer;
    display: flex;
    align-items: center;
    gap: 6px;
    transition: all 0.14s;
  }
  .partner-chip:hover {
    border-color: var(--accent-blue);
    background: #E0F2FE;
  }

  .corr-table {
    width: 100%;
    border-collapse: collapse;
    font-size: 12px;
  }
  .corr-table th, .corr-table td {
    padding: 7px 9px;
    border-bottom: 1px solid #E2E8F0;
    text-align: left;
  }
  .corr-table th {
    background: #F8FAFC;
    font-weight: 800;
    color: var(--text-muted);
    font-size: 10.5px;
    text-transform: uppercase;
  }

  .prose-card {
    background: #F8FAFC;
    border: 1px solid #E2E8F0;
    border-radius: 8px;
    padding: 12px 14px;
    font-size: 12.5px;
    line-height: 1.55;
    color: var(--text-dark);
    margin-bottom: 12px;
  }

  /* FULLSCREEN 3D MODAL */
  .modal-3d {
    position: fixed;
    inset: 0;
    background: rgba(15, 23, 42, 0.92);
    z-index: 200;
    display: none;
    flex-direction: column;
  }
  .modal-3d.open {
    display: flex;
  }
  .modal-3d-top {
    padding: 14px 22px;
    background: #0F172A;
    border-bottom: 1px solid #334155;
    display: flex;
    justify-content: space-between;
    align-items: center;
    color: #F8FAFC;
  }
  .modal-3d-canvas {
    flex: 1;
    width: 100%;
    position: relative;
  }

  /* AMORPHOUS PHYSICS & GLASS THEORY GUIDE MODAL */
  .guide-btn {
    background: linear-gradient(135deg, #0369A1 0%, #4F46E5 100%);
    color: #FFFFFF;
    font-weight: 800;
    font-size: 11.5px;
    border: none;
    border-radius: 7px;
    padding: 7px 12px;
    cursor: pointer;
    display: inline-flex;
    align-items: center;
    gap: 6px;
    box-shadow: 0 2px 6px rgba(2, 132, 199, 0.28);
    transition: transform 0.14s, box-shadow 0.14s;
    white-space: nowrap;
  }
  .guide-btn:hover {
    transform: translateY(-1px);
    box-shadow: 0 4px 10px rgba(79, 70, 229, 0.36);
  }

  .modal-guide {
    position: fixed;
    inset: 0;
    background: rgba(15, 23, 42, 0.78);
    backdrop-filter: blur(3px);
    z-index: 220;
    display: none;
    align-items: center;
    justify-content: center;
    padding: 18px;
  }
  .modal-guide.open {
    display: flex;
  }
  .guide-dialog {
    background: #FFFFFF;
    width: min(1080px, 96vw);
    max-height: 90vh;
    border-radius: 12px;
    box-shadow: 0 20px 50px rgba(0, 0, 0, 0.42);
    display: flex;
    flex-direction: column;
    overflow: hidden;
    border: 1px solid #CBD5E1;
  }
  .guide-header {
    padding: 16px 22px;
    background: linear-gradient(135deg, #0F172A 0%, #1E293B 100%);
    color: #F8FAFC;
    display: flex;
    justify-content: space-between;
    align-items: center;
    border-bottom: 1px solid #334155;
  }
  .guide-header h2 {
    margin: 0;
    font-size: 17px;
    font-weight: 900;
    color: #38BDF8;
    letter-spacing: -0.2px;
  }
  .guide-header p {
    margin: 3px 0 0;
    font-size: 12px;
    color: #CBD5E1;
  }
  .guide-body {
    padding: 18px 22px;
    overflow-y: auto;
    display: flex;
    flex-direction: column;
    gap: 14px;
    background: #F8FAFC;
  }
  .guide-grid {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(460px, 1fr));
    gap: 12px;
  }
  .guide-card {
    background: #FFFFFF;
    border: 1px solid #CBD5E1;
    border-radius: 9px;
    padding: 14px 16px;
    box-shadow: 0 1px 3px rgba(15, 23, 42, 0.05);
  }
  .guide-card h3 {
    margin: 0 0 6px;
    font-size: 13.5px;
    font-weight: 900;
    color: #0F172A;
    display: flex;
    align-items: center;
    gap: 7px;
  }
  .guide-card p, .guide-card li {
    font-size: 12px;
    line-height: 1.55;
    color: #334155;
    margin: 4px 0;
  }
  .guide-card ul {
    margin: 6px 0 0 18px;
    padding: 0;
  }
  .guide-tag {
    font-size: 10px;
    font-weight: 800;
    padding: 2px 7px;
    border-radius: 4px;
    text-transform: uppercase;
  }

  /* SRO & MRO STRUCTURAL CHARTS (TAB 5) */
  .sro-badge-row {
    display: flex;
    flex-wrap: wrap;
    gap: 5px;
    margin-top: 6px;
    align-items: center;
  }
  .sro-pill, .sro-badge {
    font-size: 10.5px;
    font-weight: 700;
    background: #F1F5F9;
    border: 1px solid #CBD5E1;
    color: #1E293B;
    padding: 2px 7px;
    border-radius: 4px;
    white-space: nowrap;
  }
  .sro-jump-btn {
    font-size: 10.5px;
    font-weight: 800;
    background: #E0F2FE;
    border: 1px solid #7DD3FC;
    color: #0369A1;
    padding: 2px 8px;
    border-radius: 4px;
    cursor: pointer;
    margin-left: auto;
  }
  .sro-jump-btn:hover {
    background: #0369A1;
    color: #FFFFFF;
  }
  .sro-chart-card, .sro-plot-card {
    background: #FFFFFF;
    border: 1px solid #CBD5E1;
    border-radius: 9px;
    padding: 12px 14px;
    margin-bottom: 12px;
    box-shadow: 0 1px 2px rgba(15, 23, 42, 0.04);
  }
  .sro-chart-title, .sro-plot-card h4 {
    font-size: 12.5px;
    font-weight: 900;
    color: #0F172A;
    margin-bottom: 6px;
    display: flex;
    justify-content: space-between;
    align-items: center;
    flex-wrap: wrap;
    gap: 6px;
  }
  .sro-chart-sub, .sro-caption {
    font-size: 11px;
    color: #475569;
    margin-top: 6px;
    line-height: 1.45;
  }
  .sro-svg {
    width: 100%;
    height: auto;
    display: block;
    background: #FAFCFF;
    border: 1px solid #E2E8F0;
    border-radius: 6px;
    margin: 4px 0;
  }
  .partial-table {
    width: 100%;
    border-collapse: collapse;
    font-size: 11px;
    margin-top: 8px;
    background: #F8FAFC;
    border: 1px solid #E2E8F0;
    border-radius: 6px;
    overflow: hidden;
  }
  .partial-table th {
    background: #F1F5F9;
    color: #334155;
    font-weight: 800;
    text-align: left;
    padding: 5px 8px;
    border-bottom: 1px solid #CBD5E1;
  }
  .partial-table td {
    padding: 5px 8px;
    border-bottom: 1px solid #E2E8F0;
    color: #1E293B;
  }
  .partial-table tr:last-child td {
    border-bottom: none;
  }
  .ring-bar-row {
    display: grid;
    grid-template-columns: 165px 1fr 48px;
    align-items: center;
    gap: 8px;
    font-size: 11px;
    margin-bottom: 5px;
  }
  .ring-bar-lbl {
    font-weight: 700;
    color: #1E293B;
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
  }
  .ring-bar-track {
    height: 11px;
    background: #F1F5F9;
    border-radius: 5px;
    overflow: hidden;
    border: 1px solid #E2E8F0;
  }
  .ring-bar-fill {
    height: 100%;
    border-radius: 4px;
  }
  .ring-bar-val {
    font-weight: 800;
    color: #334155;
    text-align: right;
  }
  .cooc-sys-list {
    display: flex;
    flex-wrap: wrap;
    gap: 4px;
  }
  .cooc-sys-pill {
    display: inline-block;
    font-size: 10.5px;
    font-weight: 700;
    background: #F0F9FF;
    border: 1px solid #BAE6FD;
    color: #0369A1;
    padding: 1.5px 6px;
    border-radius: 4px;
    cursor: pointer;
    transition: all 0.12s ease;
  }
  .cooc-sys-pill:hover {
    background: #0369A1;
    border-color: #0369A1;
    color: #FFFFFF;
  }
  .prov-badge {
    display: inline-flex;
    align-items: center;
    gap: 4px;
    font-size: 10px;
    font-weight: 800;
    padding: 2px 7px;
    border-radius: 4px;
    white-space: nowrap;
  }
  .prov-exp {
    background: #ECFDF5;
    border: 1px solid #6EE7B7;
    color: #047857;
  }
  .prov-recon {
    background: #EEF2FF;
    border: 1px solid #C7D2FE;
    color: #3730A3;
  }
  .prov-banner {
    border-radius: 8px;
    padding: 9px 12px;
    margin-bottom: 10px;
    font-size: 11.5px;
    line-height: 1.45;
  }
  .prov-banner.exp {
    background: #F0FDF4;
    border: 1.5px solid #86EFAC;
    color: #14532D;
  }
  .prov-banner.recon {
    background: #F8FAFC;
    border: 1.5px solid #CBD5E1;
    color: #1E293B;
  }

  .heatmap-legend-bar {
    display: flex;
    align-items: center;
    justify-content: space-between;
    flex-wrap: wrap;
    gap: 10px;
    background: #FFFFFF;
    border: 1px solid #CBD5E1;
    border-radius: 9px;
    padding: 8px 13px;
    margin-top: -6px;
    margin-bottom: 14px;
    font-size: 11.5px;
    color: #334155;
    box-shadow: 0 1px 3px rgba(15, 23, 42, 0.04);
  }
  .heatmap-scale-wrap {
    display: flex;
    align-items: center;
    gap: 8px;
    flex: 1;
    min-width: 240px;
    max-width: 520px;
  }
  .heatmap-grad-bar {
    flex: 1;
    height: 12px;
    border-radius: 6px;
    border: 1px solid #94A3B8;
    min-width: 120px;
  }
  .heatmap-na-swatch {
    display: inline-flex;
    align-items: center;
    gap: 5px;
    font-size: 11px;
    font-weight: 700;
    color: #475569;
  }
  .heatmap-na-box {
    width: 16px;
    height: 12px;
    border-radius: 3px;
    border: 1px solid #94A3B8;
    display: inline-block;
  }

  /* COLLAPSIBLE SECONDARY TOOLBAR & EXPORTS */
  .more-filters-panel {
    display: none;
    flex-direction: column;
    gap: 8px;
    background: #FFFFFF;
    border: 1px solid #CBD5E1;
    border-radius: 10px;
    padding: 10px 13px;
    margin-top: -6px;
    margin-bottom: 14px;
    box-shadow: 0 2px 6px rgba(15, 23, 42, 0.05);
  }
  .more-filters-panel.open {
    display: flex;
  }
  .more-filters-row {
    display: flex;
    align-items: center;
    justify-content: space-between;
    flex-wrap: wrap;
    gap: 8px;
  }
  .more-filters-badge {
    display: inline-flex;
    align-items: center;
    justify-content: center;
    min-width: 16px;
    height: 16px;
    padding: 0 5px;
    border-radius: 999px;
    background: #0369A1;
    color: #FFFFFF;
    font-size: 10px;
    font-weight: 900;
  }
  .export-btn {
    border: 1px solid #0369A1;
    background: #F0F9FF;
    color: #0369A1;
    font-size: 11px;
    font-weight: 800;
    padding: 5px 10px;
    border-radius: 6px;
    cursor: pointer;
    display: inline-flex;
    align-items: center;
    gap: 5px;
    transition: all 0.14s ease;
  }
  .export-btn:hover {
    background: #0369A1;
    color: #FFFFFF;
  }

  /* PROGRESSIVE DISCLOSURE ACCORDIONS & PROBE BAR */
  .adv-details, .sro-extra-details {
    margin-top: 12px;
    border: 1px solid #CBD5E1;
    border-radius: 9px;
    background: #FFFFFF;
    overflow: hidden;
  }
  .adv-details > summary, .sro-extra-details > summary {
    padding: 10px 13px;
    font-size: 12px;
    font-weight: 800;
    color: #0F172A;
    background: #F8FAFC;
    cursor: pointer;
    user-select: none;
    list-style: none;
    display: flex;
    align-items: center;
    justify-content: space-between;
  }
  .adv-details > summary::-webkit-details-marker,
  .sro-extra-details > summary::-webkit-details-marker {
    display: none;
  }
  .adv-details > summary:hover, .sro-extra-details > summary:hover {
    background: #F1F5F9;
    color: #0284C7;
  }
  .adv-details-body, .sro-extra-body {
    padding: 12px 13px;
    border-top: 1px solid #E2E8F0;
  }
  .probe-bar {
    display: flex;
    justify-content: space-between;
    align-items: center;
    flex-wrap: wrap;
    gap: 8px;
    margin-bottom: 10px;
    background: #F8FAFC;
    border: 1px solid #CBD5E1;
    border-radius: 7px;
    padding: 7px 10px;
  }
  .dp-pill {
    display: inline-flex;
    align-items: center;
    gap: 4px;
    font-size: 9.5px;
    font-weight: 800;
    letter-spacing: 0.2px;
    padding: 1.5px 6px;
    border-radius: 999px;
    border: 1px solid transparent;
    white-space: nowrap;
    vertical-align: middle;
    text-transform: none;
    line-height: 1.3;
  }
  .dp-real {
    background: #ECFDF5;
    color: #065F46;
    border-color: #6EE7B7;
  }
  .dp-recon {
    background: #EFF6FF;
    color: #1E40AF;
    border-color: #93C5FD;
  }
  .dp-model {
    background: #FFFBEB;
    color: #92400E;
    border-color: #FCD34D;
  }
  .provenance-key-bar {
    display: flex;
    align-items: center;
    flex-wrap: wrap;
    gap: 8px 14px;
    background: #FFFFFF;
    border: 1px solid #CBD5E1;
    border-radius: 8px;
    padding: 7px 12px;
    margin-bottom: 10px;
    font-size: 11px;
    color: #334155;
  }
  .probe-toggle-group {
    display: inline-flex;
    background: #E2E8F0;
    border-radius: 6px;
    padding: 2px;
    gap: 2px;
  }
  .probe-btn {
    border: none;
    background: transparent;
    color: #475569;
    font-size: 11px;
    font-weight: 800;
    padding: 4px 10px;
    border-radius: 5px;
    cursor: pointer;
  }
  .probe-btn.active {
    background: #0F172A;
    color: #FFFFFF;
  }
  .gfa-pill {
    font-size: 10px;
    font-weight: 800;
    padding: 2px 6px;
    border-radius: 4px;
    background: #F1F5F9;
    border: 1px solid #CBD5E1;
    color: #334155;
  }
  .theory-doi-link {
    display: inline-block;
    font-size: 10.5px;
    font-weight: 700;
    color: #6D28D9;
    background: #F5F3FF;
    border: 1px solid #DDD6FE;
    padding: 2px 7px;
    border-radius: 4px;
    text-decoration: none;
    margin-top: 4px;
  }
  .theory-doi-link:hover {
    background: #EDE9FE;
    text-decoration: underline;
  }
  .adv-callout-card {
    background: linear-gradient(135deg, #F0F9FF 0%, #F5F3FF 100%);
    border: 1.5px solid #BAE6FD;
    border-left: 4px solid #0284C7;
    border-radius: 8px;
    padding: 10px 12px;
    margin-bottom: 12px;
  }

  /* VIEW 2: CRYSTAL VS. AMORPHOUS ADVANTAGES EXPLORER */
  .adv-header-card {
    background: #FFFFFF;
    border: 1px solid #CBD5E1;
    border-radius: 10px;
    padding: 14px 18px;
    margin-bottom: 14px;
    box-shadow: 0 1px 3px rgba(15, 23, 42, 0.04);
  }
  .adv-domain-chips {
    display: flex;
    flex-wrap: wrap;
    gap: 7px;
    margin-top: 10px;
  }
  .adv-domain-chip {
    border: 1px solid #CBD5E1;
    background: #F8FAFC;
    color: #1E293B;
    font-size: 11.5px;
    font-weight: 800;
    padding: 6px 12px;
    border-radius: 999px;
    cursor: pointer;
    transition: all 0.14s;
  }
  .adv-domain-chip:hover {
    background: #E2E8F0;
  }
  .adv-domain-chip.active {
    background: #0F172A;
    color: #FFFFFF;
    border-color: #0F172A;
  }
  .adv-domain-banner {
    background: #FFFFFF;
    border: 1px solid #CBD5E1;
    border-left: 4px solid #0284C7;
    border-radius: 9px;
    padding: 12px 15px;
    margin-bottom: 14px;
    font-size: 12.5px;
    color: #334155;
  }
  .adv-grid {
    display: grid;
    grid-template-columns: repeat(auto-fill, minmax(430px, 1fr));
    gap: 14px;
  }
  .adv-card {
    background: #FFFFFF;
    border: 1px solid #CBD5E1;
    border-radius: 10px;
    padding: 14px 16px;
    display: flex;
    flex-direction: column;
    justify-content: space-between;
    gap: 10px;
    box-shadow: 0 1px 3px rgba(15, 23, 42, 0.05);
  }
  .adv-card-head {
    display: flex;
    justify-content: space-between;
    align-items: flex-start;
    gap: 8px;
  }
  .adv-metric-compare {
    display: grid;
    grid-template-columns: 1fr 1fr;
    gap: 8px;
  }
  .adv-metric-side {
    background: #F8FAFC;
    border: 1px solid #E2E8F0;
    border-radius: 7px;
    padding: 8px 10px;
  }
  .adv-metric-side.amorph {
    background: #F0F9FF;
    border-color: #BAE6FD;
  }
  .adv-bar-wrap {
    display: flex;
    flex-direction: column;
    gap: 4px;
    font-size: 10.5px;
    font-weight: 700;
    color: #475569;
  }
  .adv-bar-row {
    display: grid;
    grid-template-columns: 68px minmax(90px, 1fr) minmax(0, 145px);
    align-items: center;
    gap: 8px;
  }
  .adv-bar-val {
    font-size: 10.5px;
    font-weight: 800;
    color: #0F172A;
    max-width: 145px;
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
  }
  .adv-meta-pills {
    display: flex;
    flex-wrap: wrap;
    gap: 6px;
    margin-top: 8px;
  }
  .adv-meta-pill {
    font-size: 10px;
    font-weight: 800;
    padding: 2px 7px;
    border-radius: 4px;
    background: #F1F5F9;
    border: 1px solid #CBD5E1;
    color: #334155;
  }
  .adv-bar-track {
    height: 8px;
    background: #F1F5F9;
    border-radius: 4px;
    overflow: hidden;
  }
  .adv-bar-fill {
    height: 100%;
    border-radius: 4px;
  }
  .adv-factor-pill {
    display: inline-block;
    font-size: 11px;
    font-weight: 900;
    background: #ECFDF5;
    border: 1px solid #6EE7B7;
    color: #047857;
    padding: 2px 9px;
    border-radius: 999px;
  }
  .adv-el-pill {
    font-size: 11px;
    font-weight: 800;
    background: #EFF6FF;
    border: 1px solid #BFDBFE;
    color: #1D4ED8;
    padding: 2px 8px;
    border-radius: 5px;
    cursor: pointer;
  }
  .adv-el-pill:hover {
    background: #1D4ED8;
    color: #FFFFFF;
  }

  /* VIEW 3: FORMULA AMORPHIZABILITY CALCULATOR */
  .calc-layout {
    display: grid;
    grid-template-columns: minmax(320px, 430px) 1fr;
    gap: 16px;
    align-items: start;
  }
  .calc-card {
    background: #FFFFFF;
    border: 1px solid #CBD5E1;
    border-radius: 10px;
    padding: 16px 18px;
    box-shadow: 0 1px 3px rgba(15, 23, 42, 0.05);
  }
  .calc-input-row {
    display: flex;
    gap: 8px;
    margin-top: 8px;
  }
  .calc-input {
    flex: 1;
    padding: 9px 12px;
    font-size: 14px;
    font-weight: 700;
    border: 1.5px solid #CBD5E1;
    border-radius: 7px;
    color: var(--text-dark);
    outline: none;
  }
  .calc-input:focus {
    border-color: var(--accent-blue);
  }
  .calc-presets {
    display: flex;
    flex-wrap: wrap;
    gap: 6px;
    margin-top: 10px;
  }
  .calc-preset-chip {
    border: 1px solid #CBD5E1;
    background: #F8FAFC;
    color: #0F172A;
    font-size: 11px;
    font-weight: 800;
    padding: 4px 9px;
    border-radius: 6px;
    cursor: pointer;
  }
  .calc-preset-chip:hover {
    background: #E0F2FE;
    border-color: #0284C7;
  }
  .calc-status-banner {
    border-radius: 8px;
    padding: 11px 14px;
    margin-bottom: 12px;
    border: 1.5px solid #CBD5E1;
    background: #F8FAFC;
  }
  .calc-status-banner.optimal {
    background: #ECFDF5;
    border-color: #6EE7B7;
    color: #064E3B;
  }
  .calc-status-banner.moderate {
    background: #FEFCE8;
    border-color: #FDE047;
    color: #713F12;
  }
  .calc-status-banner.poor {
    background: #FEF2F2;
    border-color: #FCA5A5;
    color: #7F1D1D;
  }

  /* MOBILE & TABLET RESPONSIVENESS */
  @media (max-width: 960px) {
    body {
      padding: 10px 10px 24px;
      overflow-x: hidden;
    }
    .title-group h1 {
      font-size: 22px;
    }
    .toolbar {
      padding: 8px 10px;
    }
    .search-input {
      width: 100%;
      min-width: 200px;
    }
    .adv-grid {
      grid-template-columns: 1fr;
    }
    .calc-layout {
      grid-template-columns: 1fr;
    }
    .metric-grid,
    .metric-grid.cols-4 {
      grid-template-columns: repeat(2, 1fr);
    }
    .inspection-drawer {
      width: 100vw;
      max-width: 100vw;
      right: -105vw;
    }
  }

  @media (max-width: 768px) {
    .toolbar {
      flex-direction: column;
      align-items: stretch;
    }
    .toolbar-right {
      flex-direction: column;
      align-items: stretch;
      width: 100%;
    }
    .filter-group {
      width: 100%;
    }
    .search-wrap,
    .search-input,
    .mode-select {
      width: 100%;
      min-width: 0;
      max-width: 100%;
    }
    .more-filters-row {
      flex-direction: column;
      align-items: stretch;
    }
    .guide-grid {
      grid-template-columns: 1fr;
    }
  }
</style>
</head>
<body>
<div class="app-container">
  <!-- HEADER -->
  <header class="top-header">
    <div class="title-group">
      <h1>AMORPHOUS PERIODIC TABLE</h1>
      <p>Full-Color Amorphous Phase Formers &amp; Intermediates (__COUNT_FULL__) &bull; Diagonal Half-Color Network Modifiers (__COUNT_HALF__) &bull; __TOTAL_SYS__ Crossref/OpenAlex-Verified Systems</p>
    </div>
    <div class="kpi-strip">
      <button class="guide-btn" onclick="openGuideModal()" title="Read the interactive guide to amorphous solid-state physics, glass roles, BMGs, Hellman &amp; major group thin films, and diffraction/RDF provenance">
        &#128214; Amorphous Physics &amp; Glass Theory Guide
      </button>
      <div class="kpi-pill" onclick="setQuickFilter('all')" id="kpi-all" role="button" tabindex="0" aria-label="Show all 118 elements">
        <span class="kpi-val">118 Elements</span>
        <span class="kpi-lbl" id="kpiTotalSysLbl">__TOTAL_SYS__ Verified Systems</span>
      </div>
      <div class="kpi-pill" onclick="setQuickFilter('full')" id="kpi-full" role="button" tabindex="0" aria-label="Filter __COUNT_FULL__ full-color amorphous former and intermediate elements">
        <span class="kpi-val" style="color:#0369A1;">__COUNT_FULL__ Full Color</span>
        <span class="kpi-lbl">Makes Amorphous Possible</span>
      </div>
      <div class="kpi-pill" onclick="setQuickFilter('half')" id="kpi-half" role="button" tabindex="0" aria-label="Filter __COUNT_HALF__ half-color modifier and cage elements">
        <span class="kpi-val" style="color:#BE185D;">__COUNT_HALF__ Half Color</span>
        <span class="kpi-lbl">In Reported Systems (Modifiers)</span>
      </div>
      <div class="kpi-pill" onclick="setQuickFilter('tet')" id="kpi-tet" role="button" tabindex="0" aria-label="Filter __COUNT_TET__ verified CN=4 tetrahedral motif elements">
        <span class="kpi-val" style="color:#0369A1;">&#9670; __COUNT_TET__ Tetrahedral</span>
        <span class="kpi-lbl">Verified CN=4 Network Motif</span>
      </div>
      <div class="kpi-pill" onclick="setQuickFilter('none')" id="kpi-none" role="button" tabindex="0" aria-label="Filter __COUNT_NONE__ unreported white elements">
        <span class="kpi-val" style="color:#475569;">__COUNT_NONE__ White</span>
        <span class="kpi-lbl">Unreported in Catalog</span>
      </div>
    </div>
  </header>

  <!-- 3-VIEW NAVIGATION BAR -->
  <nav class="view-nav" aria-label="Primary Views">
    <button class="view-tab active" data-view="ptable" onclick="switchMainView('ptable')">1. Periodic Table</button>
    <button class="view-tab" data-view="advantages" onclick="switchMainView('advantages')">2. Crystal vs. Amorphous Advantages</button>
    <button class="view-tab" data-view="calculator" onclick="switchMainView('calculator')">3. Formula Amorphizability Calculator</button>
  </nav>

  <!-- VIEW 1: PERIODIC TABLE -->
  <section class="main-view active" id="view-ptable">
    <!-- PRIMARY TOOLBAR -->
    <div class="toolbar">
      <div class="filter-group">
        <span class="toolbar-label">Filter:</span>
        <button class="filter-btn active" data-filter="all" onclick="setQuickFilter('all')">All (118)</button>
        <button class="filter-btn" data-filter="full" onclick="setQuickFilter('full')">Full Color (__COUNT_FULL__)</button>
        <button class="filter-btn" data-filter="half" onclick="setQuickFilter('half')">Half Color (__COUNT_HALF__)</button>
        <button class="filter-btn" data-filter="tet" onclick="setQuickFilter('tet')">&#9670; CN=4 (__COUNT_TET__)</button>
        <button class="filter-btn" data-filter="none" onclick="setQuickFilter('none')">White (__COUNT_NONE__)</button>
      </div>

      <div class="toolbar-right">
        <label class="toolbar-label" for="colorModeSelect">Color Mode:</label>
        <select id="colorModeSelect" class="mode-select" onchange="setColorMode(this.value)">
          <option value="role">Structural Role (Full vs. Half Split) [Real Data]</option>
          <option value="systems">System Frequency Heatmap (N = 0–__MAX_OCC__ sys) [Real Data]</option>
          <option value="score">Amorphous Induction Score S_i (0–100) [Model Estimate]</option>
          <option value="tg">Mean Glass Transition Tg (K) [Real Data]</option>
          <option value="rc">Critical Cooling Rate log10(Rc) [Real Data + Model Estimate]</option>
          <option value="tet_frac">Tetrahedral CN=4 Fraction Heatmap [Real Data]</option>
        </select>

        <div class="search-wrap">
          <input
            type="text"
            id="searchInput"
            class="search-input"
            placeholder="Search symbol, formula, DOI, author, or title (e.g. SiO2, Inoue, 10.1038/)..."
            oninput="handleSearch(this.value)"
          >
          <button class="search-clear" id="searchClearBtn" onclick="clearSearch()">&times;</button>
        </div>

        <button class="filter-btn" id="btnMoreFilters" aria-expanded="false" onclick="toggleMoreFilters()">
          More Filters &amp; Exports &#9662;
          <span class="more-filters-badge" id="moreFiltersBadge" style="display:none;">1</span>
        </button>
      </div>
    </div>

    <!-- COLLAPSIBLE SECONDARY TOOLBAR: CLASSES, REGIMES & EXPORTS -->
    <div class="more-filters-panel" id="moreFiltersPanel">
      <div class="more-filters-row">
        <div class="filter-group">
          <span class="toolbar-label">Class:</span>
          <button class="filter-btn" data-filter="class:Oxide" onclick="setQuickFilter('class:Oxide')">Oxides (__COUNT_OXIDE__ sys)</button>
          <button class="filter-btn" data-filter="class:Chalcogenide" onclick="setQuickFilter('class:Chalcogenide')">Chalcogenides (__COUNT_CHALC__ sys)</button>
          <button class="filter-btn" data-filter="class:Metallic Glass" onclick="setQuickFilter('class:Metallic Glass')">Metallic Glasses (__COUNT_MG__ sys)</button>
          <button class="filter-btn" data-filter="class:Covalent Network" onclick="setQuickFilter('class:Covalent Network')">Covalent (__COUNT_COV__ sys)</button>
          <button class="filter-btn" data-filter="class:Halide" onclick="setQuickFilter('class:Halide')">Halides (__COUNT_HALIDE__ sys)</button>
        </div>
        <div class="filter-group">
          <button class="export-btn" onclick="exportCatalogCSV()">&#11015; Export Filtered Catalog (.csv)</button>
          <button class="export-btn" onclick="exportCatalogBibTeX()">&#11015; Export Citations (.bib)</button>
        </div>
      </div>
      <div class="more-filters-row">
        <div class="filter-group">
          <span class="toolbar-label">Synthesis Regime:</span>
          <button class="filter-btn" data-filter="regime:bulk_melt_quenched" onclick="setQuickFilter('regime:bulk_melt_quenched')" title="Conventional melt-quenched bulk glasses &amp; bulk metallic glasses (Rc ~ 10^-2 to 10^3 K/s)">Bulk Melt-Quenched (__COUNT_BULK__)</button>
          <button class="filter-btn" data-filter="regime:rapid_quenched_ribbon" onclick="setQuickFilter('regime:rapid_quenched_ribbon')" title="Melt-spun ribbons, splat-quenched, or containerless levitation-quenched glasses (Rc ~ 10^4 to 10^6 K/s)">Rapid-Quenched Ribbon (__COUNT_RIBBON__)</button>
          <button class="filter-btn" data-filter="regime:vapor_thin_film" onclick="setQuickFilter('regime:vapor_thin_film')" title="Vapor-deposited, sputtered, MBE, PECVD, ALD, or ion-beam amorphized thin films (Rc > 10^8 K/s)">Vapor / Thin-Film (__COUNT_VAPOR__)</button>
          <button class="filter-btn" data-filter="regime:chemical_solid_state" onclick="setQuickFilter('regime:chemical_solid_state')" title="Sol-gel, mechanochemical ball-milling, solid-state reaction, or pressure-induced amorphization">Solid-State / Chemical (__COUNT_CHEM__)</button>
        </div>
      </div>
    </div>

    <div class="provenance-key-bar" id="provenanceKeyBar" aria-label="Data Provenance Key">
      <strong style="color:#0F172A;white-space:nowrap;">Data Provenance Key:</strong>
      <span><span class="dp-pill dp-real">&#9679; Real Data</span> Peer-reviewed catalog (__TOTAL_SYS__ systems, DOIs, CN=4, T<sub>g</sub>/T<sub>x</sub>, 3 measured R<sub>c</sub>, co-occurrence, View 2 benchmarks)</span>
      <span><span class="dp-pill dp-recon">&#9679; Reconstruction</span> Coordination-conserving Fourier S(Q)/g(r), P(&theta;), &amp; composition-weighted topology curves</span>
      <span><span class="dp-pill dp-model">&#9679; Model Estimate</span> Regime R<sub>c</sub> estimates (229 sys), S<sub>i</sub> score, 3D motif schematics, &amp; View 3 calculator</span>
    </div>

    <div class="heatmap-legend-bar" id="heatmapLegendBar" style="display:none;" aria-live="polite"></div>

    <!-- 18-COLUMN PERIODIC TABLE GRID (MOBILE SCROLLABLE) -->
    <div class="ptable-scroll-wrap">
      <div class="ptable-grid" id="ptableGrid">
        <!-- Injected dynamically by JS -->
      </div>
    </div>

    <!-- SCIENTIFIC METHODOLOGY FOOTER -->
    <div class="footer-notes">
      <strong>Scientific Methodology, Crossref/OpenAlex DOI Audit &amp; Visual Encoding (<code>amorphous_materials.db</code> — __TOTAL_SYS__ Experimentally Verified Systems, __COUNT_ACTIVE__ Active Elements):</strong><br>
      &bull; <strong>100% Crossref &amp; OpenAlex Verified Citations across 5 Glass Classes &amp; 4 Synthesis Regimes:</strong> Every cataloged system across <strong>Oxides (__COUNT_OXIDE__), Metallic Glasses (__COUNT_MG__), Chalcogenides (__COUNT_CHALC__), Covalent Networks (__COUNT_COV__), and Halides (__COUNT_HALIDE__)</strong> is verified against Crossref/OpenAlex and experimentally confirmed by diffuse X-ray/neutron diffraction (<strong>FSDP</strong> <i>Q</i><sub>1</sub> in network glasses vs. <strong>Principal Diffraction Peak (PP)</strong> <i>Q</i><sub>1</sub> in metallic glasses), pair distribution function <i>g</i>(<i>r</i>), TEM SAED, and/or DSC glass transition (<i>T<sub>g</sub></i> / <i>T<sub>x</sub></i>). Spans four synthesis regimes: <strong>Bulk Melt-Quenched Glasses &amp; BMGs</strong> (__COUNT_BULK__ systems), <strong>Rapid-Quenched Ribbons &amp; Levitated Melts</strong> (__COUNT_RIBBON__ systems), <strong>Vapor-Deposited / Thin-Film Amorphous Solids</strong> (__COUNT_VAPOR__ systems), and <strong>Solid-State / Chemical Amorphization</strong> (__COUNT_CHEM__ systems; mechanochemical, sol-gel, solid-state interdiffusion).<br>
      &bull; <strong>Full Cell Coloring (__COUNT_FULL__ Elements — &ldquo;Makes Amorphous Phase Possible&rdquo;):</strong> Primary Tetrahedral Network Formers (__COUNT_CAT_1A__), Bridging Anion Formers (__COUNT_CAT_1B__), Conditional Tetrahedral Intermediates (__COUNT_CAT_2A__), Oxide/Chalcogenide/Halide/BMG Polyhedral Intermediates (__COUNT_CAT_2B__), and Metallic Cluster / BMG Host Intermediates (__COUNT_CAT_2C__) that construct the continuous random network (CRN) or icosahedral/polytetrahedral cluster backbone.<br>
      &bull; <strong>Diagonal 50/50 Half-Split Cell Coloring (__COUNT_HALF__ Elements — &ldquo;Part of Reported Amorphous Systems&rdquo;):</strong> Oxide NBO Network Modifiers, Charge Compensators, and BMG Large-Atom Topological Cages (Li–Cs, Mg–Ba, Ag, Y, La–Lu (excl. Pm), U, I, H) that participate within multicomponent amorphous matrices. Each active element cell displays its primary local coordination motif and raw verified system count (<code>CN &middot; N</code>).
    </div>
  </section>

  <!-- VIEW 2: CRYSTAL VS. AMORPHOUS ADVANTAGES EXPLORER -->
  <section class="main-view" id="view-advantages">
    <div class="adv-header-card">
      <div style="display:flex;justify-content:space-between;align-items:flex-start;flex-wrap:wrap;gap:10px;">
        <div>
          <h2 style="font-size:20px;font-weight:900;color:#0F172A;display:flex;align-items:center;gap:8px;flex-wrap:wrap;">Crystal vs. Amorphous Advantages Explorer <span class="dp-pill dp-real">&#9679; Real Data</span></h2>
          <p style="font-size:12.5px;color:#475569;margin-top:3px;">Quantitative functional benchmarks where structural disorder outperforms crystalline counterparts — spanning superconductivity, continuous composition freedom, elastic strain &amp; corrosion, superionic conductivity, optical/dielectric isotropy, and soft magnetism / PCM / topology.</p>
        </div>
      </div>
      <div class="adv-domain-chips" id="advDomainChips"></div>
    </div>
    <div id="advDomainBanner"></div>
    <div class="adv-grid" id="advCardsGrid"></div>
  </section>

  <!-- VIEW 3: FORMULA AMORPHIZABILITY CALCULATOR -->
  <section class="main-view" id="view-calculator">
    <div class="calc-layout">
      <div class="calc-card">
        <h2 style="font-size:18px;font-weight:900;color:#0F172A;display:flex;align-items:center;gap:8px;flex-wrap:wrap;">Formula Amorphizability Calculator <span class="dp-pill dp-model">&#9679; Model Estimate</span></h2>
        <p style="font-size:12px;color:#475569;margin-top:4px;line-height:1.45;">
          Enter any inorganic chemical formula or hyphenated molar composition (e.g. <code>SiO2</code>, <code>Ge10As20Se70</code>, <code>Na2O-2SiO2</code>, <code>Zr55Cu35Al10</code>, <code>Pd40Cu30Ni10P20</code>, <code>HgS-GeS2</code>, <code>Al</code>) to evaluate Phillips&ndash;Thorpe topological constraints or Inoue&ndash;Egami metallic glass frustration and match against verified systems.
        </p>
        <div class="calc-input-row">
          <input type="text" id="calcFormulaInput" class="calc-input" value="Ge10As20Se70" placeholder="Enter formula (e.g. Zr55Cu35Al10 or Na2Si2O5)..." onkeydown="if(event.key==='Enter')runFormulaCalculator()">
          <button class="guide-btn" onclick="runFormulaCalculator()" style="padding:8px 16px;">Analyze</button>
        </div>
        <div style="font-size:11px;font-weight:800;color:#64748B;text-transform:uppercase;margin-top:12px;">Preset Examples:</div>
        <div class="calc-presets">
          <button class="calc-preset-chip" onclick="loadCalcPreset('SiO2')">SiO2</button>
          <button class="calc-preset-chip" onclick="loadCalcPreset('Ge10As20Se70')">Ge10As20Se70</button>
          <button class="calc-preset-chip" onclick="loadCalcPreset('Ge20As20Se60')">Ge20As20Se60</button>
          <button class="calc-preset-chip" onclick="loadCalcPreset('Na2Si2O5')">Na2Si2O5</button>
          <button class="calc-preset-chip" onclick="loadCalcPreset('Na2O-2SiO2')">Na2O-2SiO2</button>
          <button class="calc-preset-chip" onclick="loadCalcPreset('HgS-GeS2')">HgS-GeS2</button>
          <button class="calc-preset-chip" onclick="loadCalcPreset('Zr55Cu35Al10')">Zr55Cu35Al10</button>
          <button class="calc-preset-chip" onclick="loadCalcPreset('Pd40Cu30Ni10P20')">Pd40Cu30Ni10P20</button>
          <button class="calc-preset-chip" onclick="loadCalcPreset('Cu50Zr50')">Cu50Zr50</button>
          <button class="calc-preset-chip" onclick="loadCalcPreset('Al')">Al</button>
        </div>
      </div>

      <div class="calc-card" id="calcResultsCard">
        <!-- Populated dynamically by JS -->
      </div>
    </div>
  </section>
</div>

<!-- SLIDE-OUT ELEMENT INSPECTION DRAWER -->
<div class="drawer-backdrop" id="drawerBackdrop" onclick="closeDrawer()"></div>
<aside class="inspection-drawer" id="inspectionDrawer">
  <div class="drawer-header">
    <div class="drawer-el-head">
      <div class="drawer-el-badge" id="drawerBadge">
        <div class="db-top">
          <span id="drawerZ">14</span>
          <span id="drawerTet" style="color:#0369A1;">&#9670;</span>
        </div>
        <div class="db-sym" id="drawerSym">Si</div>
        <div class="db-mass" id="drawerMass">28.085</div>
      </div>
      <div class="drawer-title-meta">
        <h2>
          <span id="drawerName">Silicon</span>
          <span class="fill-mode-tag full" id="drawerFillTag">FULL COLOR</span>
        </h2>
        <div class="drawer-subtitle" id="drawerRoleSub">Primary Tetrahedral Network Former &bull; CN=4 &middot; N=__SI_COUNT__</div>
      </div>
    </div>
    <button class="drawer-close-btn" onclick="closeDrawer()" title="Close (Esc)">&times;</button>
  </div>

  <div class="drawer-tabs">
    <button class="drawer-tab active" onclick="switchTab('overview')" data-tab="overview">1. Overview, 3D &amp; GFA</button>
    <button class="drawer-tab" onclick="switchTab('systems')" data-tab="systems" id="tabBtnSystems">2. Verified Systems (__SI_COUNT__)</button>
    <button class="drawer-tab" onclick="switchTab('structure')" data-tab="structure" id="tabBtnStructure">3. Structure: S(Q) &amp; g(r) (__SI_COUNT__)</button>
  </div>

  <div class="drawer-body">
    <!-- TAB 1: OVERVIEW, 3D MOTIF, GFA & PROGRESSIVE DISCLOSURE -->
    <div class="tab-pane active" id="pane-overview">
      <div class="viewer-card">
        <div class="viewer-header">
          <div class="viewer-title-block">
            <h3 style="display:flex;align-items:center;gap:6px;flex-wrap:wrap;"><span id="motifTitle">Corner-Sharing Tetrahedral Network (MX4)</span> <span class="dp-pill dp-model" title="Idealized 3D/2D geometric schematic of verified local coordination motif (not an MD or DFT snapshot)">&#9679; Model Schematic</span></h3>
            <p id="motifCoord">CN = 4 (sp3 covalent / mixed ionic-covalent)</p>
          </div>
          <div class="viewer-controls">
            <button class="v-btn active" id="btnAutoRotate" onclick="toggleAutoRotate()">Auto-Rotate</button>
            <button class="v-btn active" id="btnPolyCage" onclick="togglePolyCage()">Polyhedra</button>
            <button class="v-btn" onclick="resetCamera()">Reset</button>
            <button class="v-btn" onclick="openFullscreen3D()">&#x26F6; Expand</button>
          </div>
        </div>
        <div class="canvas-holder" id="canvasHolder"></div>
        <div class="viewer-caption" id="motifCaption"></div>
      </div>

      <div class="section-title">Amorphous Coordination, Induction Score &amp; GFA Scorecard</div>
      <div class="metric-grid" id="overviewScorecard"></div>

      <div id="overviewAdvCallout"></div>

      <details class="adv-details" id="overviewExtraDetails">
        <summary>
          <span>Expand Co-Occurrence, Glass Mechanism &amp; Crystalline Reference</span>
          <span style="color:#0284C7;">&#9662;</span>
        </summary>
        <div class="adv-details-body">
          <div class="section-title" style="margin-top:0;">Amorphous Class, Synthesis Regime &amp; Structural Role Breakdown <span class="dp-pill dp-real">&#9679; Real Data</span></div>
          <div class="prose-card" id="overviewBreakdown"></div>

          <div class="section-title">Co-Occurring Partner Elements (Click Partner to Inspect) <span class="dp-pill dp-real">&#9679; Real Data</span></div>
          <div class="partner-chips" id="drawerPartnerChips"></div>

          <div class="section-title">Co-Occurring Element Pairs, Shared Amorphous Systems &amp; Correlation Metrics <span class="dp-pill dp-real">&#9679; Real Data</span></div>
          <div id="drawerCorrTableWrap"></div>

          <div class="section-title">Glass-Forming Structural Mechanism <span class="dp-pill dp-real">&#9679; Real Data</span></div>
          <div class="prose-card" id="drawerMechanism"></div>

          <div class="section-title">Crystalline-to-Amorphous Conversion Benchmarks <span class="dp-pill dp-real">&#9679; Real Data</span></div>
          <div id="drawerConversions"></div>

          <div class="section-title">Baseline Atomic, Electronic &amp; Crystalline Reference <span class="dp-pill dp-real">&#9679; Real Data</span></div>
          <div class="metric-grid" id="drawerAtomicGrid"></div>
        </div>
      </details>
    </div>

    <!-- TAB 2: VERIFIED AMORPHOUS SYSTEMS -->
    <div class="tab-pane" id="pane-systems">
      <div class="sys-filter-bar" style="flex-wrap:wrap;">
        <input
          type="text"
          id="sysSearchInput"
          class="sys-search"
          placeholder="Filter this element's verified systems by formula, paper title, class, regime, or DOI..."
          oninput="renderElementSystems()"
        >
        <button class="export-btn" onclick="exportElementCSV()" title="Export this element's verified systems to CSV">&#11015; Element .csv</button>
        <button class="export-btn" onclick="exportElementBibTeX()" title="Export this element's BibTeX citations">&#11015; Element .bib</button>
      </div>
      <div class="sys-list" id="drawerSystemsList"></div>
    </div>

    <!-- TAB 3: DIFFRACTION S(Q), RADIAL DISTRIBUTION FUNCTION g(r), BOND ANGLES & RINGS/VORONOI -->
    <div class="tab-pane" id="pane-structure">
      <div class="sys-filter-bar" style="background:#F1F5F9;padding:8px 10px;border-radius:7px;border:1px solid #CBD5E1;min-width:0;max-width:100%;">
        <label for="structSysSelect" style="font-size:11.5px;font-weight:800;color:#0F172A;white-space:nowrap;">Verified System:</label>
        <select id="structSysSelect" class="mode-select" style="flex:1;min-width:0;max-width:100%;overflow:hidden;text-overflow:ellipsis;" onchange="renderElementStructurePlots(this.value)"></select>
      </div>
      <div class="probe-bar">
        <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;">
          <span style="font-size:11px;font-weight:800;color:#334155;">Scattering Probe:</span>
          <div class="probe-toggle-group">
            <button class="probe-btn active" id="probeBtnXray" onclick="setStructureProbe('xray')">X-Ray f(Q)</button>
            <button class="probe-btn" id="probeBtnNeutron" onclick="setStructureProbe('neutron')">Neutron b&#772;</button>
          </div>
        </div>
        <button class="export-btn" onclick="downloadStructureSVG()">&#11015; Download S(Q) &amp; g(r) (.svg)</button>
      </div>
      <div id="structElementSummary" style="margin-bottom:10px;"></div>
      <div id="structPlotsContainer"></div>
    </div>
  </div>
</aside>

<!-- AMORPHOUS PHYSICS & GLASS THEORY GUIDE MODAL -->
<div class="modal-guide" id="modalGuide" onclick="if(event.target===this)closeGuideModal()">
  <div class="guide-dialog">
    <div class="guide-header">
      <div>
        <h2>&#128214; Amorphous Solid-State Physics &amp; Structural Glass Theory Guide</h2>
        <p>Why certain elements make the amorphous phase possible (Full Color) while others participate as modifiers/cages (Half Color)</p>
      </div>
      <button class="v-btn" onclick="closeGuideModal()" style="font-size:13px;padding:6px 14px;">Close Guide (Esc)</button>
    </div>
    <div class="guide-body">
      <div class="guide-grid">
        <div class="guide-card" style="border-left:4px solid #0284C7;">
          <h3>
            <span class="guide-tag" style="background:#E0F2FE;color:#0369A1;">1a. Primary Network Formers</span>
            Continuous Random Networks (CRN: Si, Ge, P, B, As)
          </h3>
          <p>
            By <strong>Zachariasen&rsquo;s Rules (1932)</strong> and <strong>Phillips&ndash;Thorpe Topological Constraint Theory (1979)</strong>, a covalent/oxide melt avoids crystallization when polyhedra of low coordination (<i>z</i> = 3 or 4, e.g., SiO<sub>4</sub>, GeSe<sub>4</sub>, BO<sub>3</sub>/BO<sub>4</sub>, PO<sub>4</sub>) share <strong>corners rather than edges or faces</strong>.
          </p>
          <ul>
            <li><strong>Isostatic Window (&lang;<i>r</i>&rang; &approx; 2.40):</strong> When the number of bond-stretching (<i>r</i>/2) and bond-bending (2<i>r</i> &minus; 3) constraints per atom equals the 3D degrees of freedom (<i>n<sub>c</sub></i> = 3 at mean coordination &lang;<i>r</i>&rang; = 2.40, as in As<sub>2</sub>Se<sub>3</sub> or GeSe<sub>4</sub>), the network forms a stress-free, non-periodic 3D graph without paying a macroscopic enthalpy penalty relative to the crystal.</li>
            <li><strong>Dual Role in BMGs:</strong> Metalloids (B, P, Si, Ge) also form solute-centered trigonal prisms (M<sub>9</sub>B, Pd<sub>6</sub>Ni<sub>3</sub>P) that stabilize bulk metallic glasses.</li>
          </ul>
        </div>

        <div class="guide-card" style="border-left:4px solid #059669;">
          <h3>
            <span class="guide-tag" style="background:#D1FAE5;color:#065F46;">1b. Bridging Anion Formers</span>
            Flexible Low-CN Hinges (O, S, Se, N, F, Cl, Br)
          </h3>
          <p>
            Why can&rsquo;t rigid tetrahedra alone easily pack into a strain-free glass without defects? Because a purely 4-coordinated network (<i>a</i>-Si, &lang;<i>r</i>&rang; = 4.0) is <strong>over-constrained</strong> (<i>n<sub>c</sub></i> = 7 &gt; 3).
          </p>
          <ul>
            <li><strong>2-Coordinate Rotational Hinges:</strong> Bridging anions (&ndash;O&ndash;, &ndash;S&ndash;, &ndash;Se&ndash;, &ndash;F&ndash;, &ndash;Cl&ndash;, &ndash;Br&ndash; with CN=2, or planar &ndash;N&lt; with CN=3) sit between rigid MX<sub>4</sub> tetrahedra (including halide glasses BeF<sub>2</sub>, ZnCl<sub>2</sub>, ZnBr<sub>2</sub>). Because a 2-coordinate bridge has <strong>soft inter-tetrahedral bond-bending</strong> (e.g., Si&ndash;O&ndash;Si varies continuously from 125&deg; to 165&deg;, mean &sim;144&deg;) and free dihedral torsion, it absorbs topological disorder while maintaining 100% covalent connectivity.</li>
          </ul>
        </div>

        <div class="guide-card" style="border-left:4px solid #7C3AED;">
          <h3>
            <span class="guide-tag" style="background:#EDE9FE;color:#5B21B6;">2a. Conditional Tetrahedral</span>
            Compensated Intermediates (Al, Ga, Zn, Be, C, V, Mo, W, Ti, Sn, In, Cd)
          </h3>
          <p>
            <strong>Conditional glass formers (intermediates)</strong> cannot form a single-component oxide glass by simple melt quenching (Al<sub>2</sub>O<sub>3</sub> or TiO<sub>2</sub> crystallize unless levitation-quenched or sputtered), <em>or</em> require specific chemical/energetic conditions to adopt 4-coordinate tetrahedral geometry:
          </p>
          <ul>
            <li><strong>Charge-Compensated Tetrahedra &amp; Amorphous Oxides:</strong> Trivalent Al<sup>3+</sup> and Ga<sup>3+</sup> form [AlO<sub>4</sub>]<sup>&minus;</sup> and [GaO<sub>4</sub>]<sup>&minus;</sup> when paired with modifiers, or mixed AlO<sub>4</sub>/AlO<sub>5</sub>/AlO<sub>6</sub> networks in containerless/ALD <i>a</i>-Al<sub>2</sub>O<sub>3</sub> (Benmore/Weber), high-<i>k</i> <i>a</i>-HfO<sub>2</sub>/<i>a</i>-ZrO<sub>2</sub>, LIGO <i>a</i>-Ta<sub>2</sub>O<sub>5</sub> coatings (Bassiri/Fejer), and amorphous oxide semiconductors (IGZO, ZTO, IZO — Hosono/Wager).</li>
            <li><strong>Halide / Pnictide / Ion-Beam Tetrahedra:</strong> BeF<sub>2</sub>, ZnCl<sub>2</sub>, and ZnBr<sub>2</sub> are exact tetrahedral structural analogues of SiO<sub>2</sub>; CdGeAs<sub>2</sub> and InP form tetrahedral chalcopyrite/III-V glasses; carbon forms <i>sp</i><sup>3</sup> tetrahedral amorphous carbon (<i>ta</i>-C) under energetic ion deposition.</li>
          </ul>
        </div>

        <div class="guide-card" style="border-left:4px solid #EA580C;">
          <h3>
            <span class="guide-tag" style="background:#FFEDD5;color:#9A3412;">2b &amp; 2c. BMGs &amp; Clusters</span>
            Bulk Metallic Glasses &amp; Icosahedral Frustration
          </h3>
          <p>
            Unlike covalent glasses, metallic bonds are non-directional and dense (CN=11&ndash;14). Pure liquid metals crystallize in nanoseconds because periodic FCC/BCC nuclei form effortlessly. <strong>Bulk Metallic Glasses (BMGs)</strong> defeat crystallization via <strong>Geometric &amp; Topological Frustration</strong> (Inoue&rsquo;s Rules, Johnson, Sheng/Ma &amp; Egami&rsquo;s Atomic-Level Stress Theory):
          </p>
          <ul>
            <li><strong>Five-Fold Icosahedral Short-Range Order:</strong> Solute-centered &lang;0,0,12,0&rang; icosahedra and Frank-Kasper polytetrahedra are locally denser and lower in energy than FCC/BCC, but <strong>five-fold rotational symmetry cannot tile 3D Euclidean space periodically</strong>.</li>
            <li><strong>Multi-Component Size Mismatch (&Delta;<i>r</i> / <i>r</i> &gt; 12%):</strong> Combining large (Zr, Hf, Pd, La, Gd), medium (Cu, Ni, Co, Fe, Ti), and small (Be, B, P, Si, Al) atoms creates dense cluster packing (Vitreloy-1, Zr<sub>50</sub>Cu<sub>40</sub>Al<sub>10</sub>, Pd<sub>40</sub>Cu<sub>30</sub>Ni<sub>10</sub>P<sub>20</sub>, Ni<sub>62</sub>Nb<sub>38</sub>, Fe<sub>80</sub>B<sub>20</sub>, Co<sub>80</sub>B<sub>20</sub>).</li>
          </ul>
        </div>

        <div class="guide-card" style="border-left:4px solid #0F766E;">
          <h3>
            <span class="guide-tag" style="background:#CCFBF1;color:#115E59;">5 Classes &amp; 4 Regimes</span>
            Oxides, BMGs, Chalcogenides, Covalent &amp; Halides across 4 Synthesis Regimes
          </h3>
          <p>
            Glass-forming ability depends critically on the <strong>effective cooling rate</strong> and synthesis pathway across all 5 glass classes (<strong>Oxides: __COUNT_OXIDE__</strong>, <strong>Metallic Glasses: __COUNT_MG__</strong>, <strong>Chalcogenides: __COUNT_CHALC__</strong>, <strong>Covalent Networks: __COUNT_COV__</strong>, <strong>Halides: __COUNT_HALIDE__</strong>). Open <em>More Filters &amp; Exports</em> in the toolbar to filter by synthesis regime:
          </p>
          <ul>
            <li><strong>Bulk Melt-Quenched Glasses &amp; BMGs (__COUNT_BULK__ sys, <i>R<sub>c</sub></i> ~ 10<sup>&minus;2</sup>&ndash;10<sup>3</sup> K/s):</strong> Canonical oxide, chalcogenide, halide (BeF<sub>2</sub>, ZBLAN), and bulk metallic glasses cooled from the equilibrium liquid.</li>
            <li><strong>Rapid-Quenched Melt-Spun Ribbons &amp; Levitated Melts (__COUNT_RIBBON__ sys, <i>R<sub>c</sub></i> ~ 10<sup>4</sup>&ndash;10<sup>6</sup> K/s):</strong> Marginal binary metallic glasses (Cu<sub>64</sub>Zr<sub>36</sub>, Fe<sub>80</sub>B<sub>20</sub>) and containerless aerodynamic-levitation oxides (<i>a</i>-Al<sub>2</sub>O<sub>3</sub>, <i>a</i>-TiO<sub>2</sub>).</li>
            <li><strong>Vapor-Deposited / Thin-Film Amorphous Solids (__COUNT_VAPOR__ sys, <i>R<sub>c,eff</sub></i> ~ 10<sup>8</sup>&ndash;10<sup>12</sup> K/s):</strong> E-beam co-evaporated, sputtered, ALD, or ion-implanted films (Hellman Group quantum films, Wuttig phase-change chalcogenides, Hosono oxide semiconductors).</li>
            <li><strong>Solid-State / Chemical Amorphization (__COUNT_CHEM__ sys):</strong> Mechanochemical ball-milling (Li<sub>3</sub>PS<sub>4</sub>, Na<sub>3</sub>PS<sub>4</sub>), sol-gel polycondensation, solid-state interdiffusion, and pressure-induced amorphization.</li>
          </ul>
        </div>

        <div class="guide-card" style="border-left:4px solid #DB2777;">
          <h3>
            <span class="guide-tag" style="background:#FCE7F3;color:#9D174D;">Tab 3 Structure &amp; Probes</span>
            FSDP vs. Principal Diffraction Peak (PP), X-Ray vs. Neutron &amp; Provenance
          </h3>
          <p>
            Every system in <strong>Tab 3 (Structure: <i>S</i>(<i>Q</i>) &amp; <i>g</i>(<i>r</i>))</strong> distinguishes network medium-range order from dense metallic packing and provides dual X-ray / neutron Faber&ndash;Ziman weighting:
          </p>
          <ul>
            <li><strong>FSDP (Network Glasses) vs. Principal Diffraction Peak PP (Metallic Glasses):</strong> Covalent/oxide/chalcogenide/halide glasses display a low-<i>Q</i> <strong>First Sharp Diffraction Peak (FSDP)</strong> (<i>Q</i><sub>1</sub> ~ 1.0&ndash;2.1 &Aring;<sup>&minus;1</sup>) from cage/ring MRO; metallic glasses lack an FSDP and instead exhibit a dense nearest-neighbor <strong>Principal Diffraction Peak (PP)</strong> at <i>Q</i><sub>1</sub> ~ 2.5&ndash;3.2 &Aring;<sup>&minus;1</sup> (Ehrenfest <i>Q</i><sub>1</sub><i>r</i><sub>1</sub> &approx; 7.7).</li>
            <li><strong>&#128300; Lit. Benchmark Peak Anchors + Fourier-Consistent Curves (__COUNT_BENCH__ Canonical Systems):</strong> Continuous <i>S</i>(<i>Q</i>) and <i>g</i>(<i>r</i>) curves are coordination-conserving Lorch-Fourier analytic reconstructions anchored to published X-ray/neutron diffraction peak positions (<i>Q</i><sub>FSDP</sub>, <i>Q</i><sub>1</sub>, <i>Q</i><sub>2</sub>, <i>r</i><sub>1</sub>, <i>r</i><sub>2</sub>, first-shell CN, and bond angles &theta;&#772;) rather than raw point-by-point digitized experimental spectra, using X-ray <i>f<sub>&alpha;</sub></i>(<i>Q</i>)<i>f<sub>&beta;</sub></i>(<i>Q</i>) and signed NIST coherent neutron (<i>b<sub>&alpha;</sub>b<sub>&beta;</sub></i>, capturing negative-<i>b</i> contrast in H, Li, Ti, Mn, V) weighting.</li>
          </ul>
        </div>
      </div>
    </div>
  </div>
</div>

<!-- FULLSCREEN 3D MODAL -->
<div class="modal-3d" id="modal3D">
  <div class="modal-3d-top">
    <div>
      <strong id="modal3DTitle" style="font-size:16px;color:#38BDF8;">3D Local Coordination Motif</strong>
      <span id="modal3DSub" style="font-size:13px;color:#CBD5E1;margin-left:12px;"></span>
    </div>
    <button class="v-btn" onclick="closeFullscreen3D()" style="font-size:13px;padding:6px 14px;">Close Fullscreen (Esc)</button>
  </div>
  <div class="modal-3d-canvas" id="modal3DCanvas"></div>
</div>

<script>
window.AMORPHOUS_DATA = __AMORPHOUS_DATA_JSON__;

(function() {
  const DATA = window.AMORPHOUS_DATA;
  const ELEMENTS = DATA.elements;
  const SRO_BY_FORMULA = DATA.systems_sro_by_formula || {};
  const ELEM_BY_Z = {};
  const ELEM_BY_SYM = {};
  const ALL_SYSTEMS_MAP = {};

  function escapeHtml(str) {
    return String(str == null ? '' : str)
      .replace(/&/g, '&amp;')
      .replace(/</g, '&lt;')
      .replace(/>/g, '&gt;')
      .replace(/"/g, '&quot;')
      .replace(/'/g, '&#39;');
  }

  const CURVE_AUDIT_FLAGS = {
    'Ta5.5Fe20Co43B31.5': 'Low-Q S_X(Q) (0.8–1.2 Å⁻¹) exhibits marginal linear-slope sensitivity under fallback regularization; retained from verified baseline solve.'
  };

  function getCurveAuditFlag(sys) {
    if (!sys) return null;
    if (sys.curve_audit_flag && sys.curve_audit_flag.flagged) return sys.curve_audit_flag.reason || 'Curve audit advisory';
    return CURVE_AUDIT_FLAGS[sys.formula] || null;
  }

  function hasMeasuredMinRc(el) {
    const gfa = el && el.gfa_summary ? el.gfa_summary : {};
    if (gfa.min_log10_rc_K_per_s == null || !gfa.measured_rc_count) return false;
    const minRc = Number(gfa.min_log10_rc_K_per_s);
    return (el.verified_systems || []).some(s =>
      s.rc_provenance === 'measured' &&
      (s.log10_rc ?? s.estimated_log10_rc_K_per_s) != null &&
      Math.abs(Number(s.log10_rc ?? s.estimated_log10_rc_K_per_s) - minRc) < 0.02
    );
  }

  ELEMENTS.forEach(el => {
    ELEM_BY_Z[el.atomic_number] = el;
    ELEM_BY_SYM[el.symbol.toLowerCase()] = el;
    (el.verified_systems || []).forEach(s => {
      if ((!s.structural_characterization || !s.structural_characterization.diffraction_sq) && SRO_BY_FORMULA[s.formula]) {
        s.structural_characterization = SRO_BY_FORMULA[s.formula];
      }
      if (!ALL_SYSTEMS_MAP[s.formula]) {
        ALL_SYSTEMS_MAP[s.formula] = {
          formula: s.formula,
          raw_formula: s.raw_formula || s.formula,
          material_class: s.material_class || '',
          synthesis_regime: s.synthesis_regime || 'bulk_melt_quenched',
          synthesis_regime_label: s.synthesis_regime_label || '',
          system_tetrahedral_flag: Number(s.system_tetrahedral_flag ?? 0),
          verification_method: s.verification_method || '',
          tg_K: s.tg_K ?? null,
          tx_K: s.tx_K ?? null,
          delta_tx_K: s.delta_tx_K ?? null,
          log10_rc: s.log10_rc ?? s.estimated_log10_rc_K_per_s ?? null,
          rc_is_direct_measurement: Boolean(s.rc_is_direct_measurement),
          rc_provenance: s.rc_provenance || null,
          reference_doi: s.reference_doi || '',
          foundational_theory_doi: s.foundational_theory_doi || '',
          foundational_theory_reference: s.foundational_theory_reference || '',
          source_reference: s.source_reference || s.reference_citation || '',
          paper_title: s.paper_title || '',
          elements: [],
          el_fracs: {}
        };
      }
      const entry = ALL_SYSTEMS_MAP[s.formula];
      if ((s.system_tetrahedral_flag ?? 0) > 0 || (s.tetrahedral_coordination_flag ?? 0) > 0) {
        entry.system_tetrahedral_flag = 1;
      }
      if (!entry.verification_method && s.verification_method) {
        entry.verification_method = s.verification_method;
      }
      if (!entry.elements.includes(el.symbol)) {
        entry.elements.push(el.symbol);
      }
      if (s.atomic_fraction !== undefined && s.atomic_fraction !== null) {
        entry.el_fracs[el.symbol] = Number(s.atomic_fraction);
      }
    });
  });
  const ALL_SYSTEMS_LIST = Object.values(ALL_SYSTEMS_MAP);

  let activeMainView = 'ptable';
  const filterState = {
    fill: 'all',
    tetOnly: false,
    cats: new Set(),
    classes: new Set(),
    regimes: new Set()
  };
  let activeColorMode = 'role';
  let searchQuery = '';
  let currentElement = ELEM_BY_Z[14]; // Default Silicon
  let activeStructProbe = 'xray';
  let currentStructSysIdx = 0;
  let activeAdvDomain = 'all';

  window.switchMainView = function(viewId) {
    const norm = String(viewId || 'ptable').replace(/^view-/, '');
    if (norm !== activeMainView) {
      const m3 = document.getElementById('modal3D');
      if (m3 && m3.classList.contains('open')) m3.classList.remove('open');
      const drawerEl = document.getElementById('inspectionDrawer');
      if (drawerEl && drawerEl.classList.contains('open')) {
        closeDrawer();
      } else {
        clearThreeScene();
      }
    }
    activeMainView = norm;
    document.querySelectorAll('.view-tab').forEach(btn => {
      btn.classList.toggle('active', btn.dataset.view === norm);
    });
    document.querySelectorAll('.main-view').forEach(sec => {
      sec.classList.toggle('active', sec.id === `view-${norm}`);
    });
    if (norm === 'advantages') {
      renderAdvantagesView();
    } else if (norm === 'calculator') {
      runFormulaCalculator();
    }
  };

  window.toggleMoreFilters = function() {
    const panel = document.getElementById('moreFiltersPanel');
    const btn = document.getElementById('btnMoreFilters');
    if (!panel) return;
    const isOpen = panel.classList.toggle('open');
    if (btn) btn.setAttribute('aria-expanded', isOpen ? 'true' : 'false');
  };

  // Build Periodic Table Grid
  function buildGrid() {
    const grid = document.getElementById('ptableGrid');
    grid.innerHTML = '';

    // Group headers (1..18)
    for (let g = 1; g <= 18; g++) {
      const gl = document.createElement('div');
      gl.className = 'group-label';
      gl.style.gridColumn = (g + 1);
      gl.style.gridRow = (g >= 3 && g <= 12) ? 4 : 1;
      gl.textContent = g;
      grid.appendChild(gl);
    }

    // Period labels (1..7)
    for (let p = 1; p <= 7; p++) {
      const pl = document.createElement('div');
      pl.className = 'period-label';
      pl.style.gridColumn = 1;
      pl.style.gridRow = p + 1;
      pl.textContent = p;
      grid.appendChild(pl);
    }

    // Box 1: How to Read Each Element Cell + Fill-Mode Key
    const box1 = document.createElement('div');
    box1.className = 'info-box box1-container';
    box1.innerHTML = `
      <div class="box-header">
        <span>BOX 1: HOW TO READ EACH ELEMENT CELL</span>
        <span style="font-size:9.5px;color:#0369A1;cursor:pointer;" role="button" tabindex="0" onclick="openDrawer(14)" aria-label="Inspect Silicon">Inspect Si &rarr;</span>
      </div>
      <div class="box1-top">
        <div class="sample-cell" onclick="openDrawer(14)" role="button" tabindex="0" aria-label="Inspect Silicon (Si), Z=14" title="Click to inspect Silicon (Z=14)">
          <div class="sc-top">
            <span>14</span>
            <span style="color:#0369A1;">&#9670;</span>
          </div>
          <div class="sc-sym">Si</div>
          <div class="sc-role">Tet Former</div>
          <div class="sc-metric">CN=4 &middot; N=__SI_COUNT__</div>
        </div>
        <div class="sample-callouts">
          <div><span class="callout-dot"></span><span><strong>Z=14:</strong> Atomic Number</span></div>
          <div><span class="callout-dot"></span><span><strong style="color:#0369A1;">&#9670;:</strong> Verified CN=4 Tetrahedral Motif</span></div>
          <div><span class="callout-dot"></span><span><strong>Si:</strong> Chemical Symbol</span></div>
          <div><span class="callout-dot"></span><span><strong>Tet Former:</strong> Structural Glass Role</span></div>
          <div><span class="callout-dot"></span><span><strong>CN=4 &middot; N=__SI_COUNT__:</strong> Coordination &amp; Systems</span></div>
        </div>
      </div>
      <div class="fill-mode-key">
        <div class="fm-row" data-filter="full" onclick="setQuickFilter('full')" role="button" tabindex="0" aria-label="Filter __COUNT_FULL__ full-color elements" title="Click to filter __COUNT_FULL__ Full-Color elements">
          <span class="fm-swatch full"></span>
          <span><strong>FULL COLOR (__COUNT_FULL__ el):</strong> Makes amorphous phase possible (Backbone/Cluster)</span>
        </div>
        <div class="fm-row" data-filter="half" onclick="setQuickFilter('half')" role="button" tabindex="0" aria-label="Filter __COUNT_HALF__ half-color modifier elements" title="Click to filter __COUNT_HALF__ Half-Color modifier elements">
          <span class="fm-swatch half"></span>
          <span><strong>HALF COLOR (__COUNT_HALF__ el):</strong> Part of reported amorphous systems (Modifiers)</span>
        </div>
        <div class="fm-row" data-filter="none" onclick="setQuickFilter('none')" role="button" tabindex="0" aria-label="Filter __COUNT_NONE__ unreported white elements" title="Click to filter __COUNT_NONE__ Unreported elements">
          <span class="fm-swatch none"></span>
          <span style="display:inline-flex;align-items:center;gap:4px;flex-wrap:wrap;"><strong>WHITE (__COUNT_NONE__ el):</strong> Unreported &nbsp;|&nbsp; <span class="fm-swatch radioactive-swatch"></span> <strong>&#9762; Radioactive</strong></span>
        </div>
      </div>
    `;
    grid.appendChild(box1);

    // Box 2: Interactive Legend & Amorphous Structural Roles
    const box2 = document.createElement('div');
    box2.className = 'info-box box2-container';
    const legendItems = [
      {
        code: 'primary_tetrahedral_former',
        fill: 'full',
        bg: '#7EC8E3',
        border: '#0284C7',
        title: '1a. Primary Tetrahedral Formers (Full, __COUNT_CAT_1A__ el)',
        desc: 'Si, Ge, P, B, As — Continuous random network (CRN) backbones'
      },
      {
        code: 'bridging_anion_former',
        fill: 'full',
        bg: '#A7F3D0',
        border: '#059669',
        title: '1b. Bridging Anion Formers (Full, __COUNT_CAT_1B__ el)',
        desc: 'O, S, Se, N, F, Cl, Br — Flexible CN=2–3 bridging ligands'
      },
      {
        code: 'conditional_tetrahedral_intermediate',
        fill: 'full',
        bg: '#C4B5FD',
        border: '#7C3AED',
        title: '2a. Conditional Tetrahedral Intermediates (Full, __COUNT_CAT_2A__ el)',
        desc: 'Al, Ga, Zn, Be, C, V, Mo, W, Ti, Sn, In, Cd — Compensated MX4'
      },
      {
        code: 'oxide_chalcogenide_intermediate',
        fill: 'full',
        bg: '#FDE68A',
        border: '#D97706',
        title: '2b. Oxide / Chalcogenide / BMG Intermediates (Full, __COUNT_CAT_2B__ el)',
        desc: 'Te, Sb, Ta, Hf, Bi, Pb, Sc, Os, Tl, Hg, Th — Polyhedral / Lone-Pair'
      },
      {
        code: 'metallic_cluster_intermediate',
        fill: 'full',
        bg: '#FDBA74',
        border: '#EA580C',
        title: '2c. Metallic Cluster / BMG Intermediates (Full, __COUNT_CAT_2C__ el)',
        desc: 'Cu, Ni, Zr, Fe, Co, Pd, Nb, Mn, Pt, Cr, Au, Ru, Rh, Re, Ir — &lt;0,0,12,0&gt; BMG'
      },
      {
        code: 'network_modifier',
        fill: 'half',
        bg: '#F9A8D4',
        border: '#DB2777',
        title: '3. Network Modifiers & Cages (Half-Split, __COUNT_HALF__ el)',
        desc: 'Li–Cs, Mg–Ba, Ag, Y, La–Lu (excl. Pm), U, I, H — Oxide NBO modifiers &amp; BMG cages'
      }
    ];

    let legHtml = `<div class="box-header"><span>BOX 2: LEGEND &amp; AMORPHOUS STRUCTURAL ROLES</span><span style="font-size:9px;color:#475569;">Click role to filter</span></div><div class="legend-grid">`;
    legendItems.forEach(item => {
      const swClass = item.fill === 'half' ? 'legend-swatch half-swatch' : 'legend-swatch';
      legHtml += `
        <div class="legend-item" data-cat="${item.code}" onclick="setQuickFilter('cat:${item.code}')" role="button" tabindex="0" aria-label="Filter by ${item.title}">
          <span class="${swClass}" style="background:${item.bg};border-color:${item.border};"></span>
          <div class="legend-text">
            <span class="legend-title">${item.title}</span>
            <span class="legend-desc">${item.desc}</span>
          </div>
        </div>
      `;
    });
    legHtml += `</div>
      <div class="legend-footer" onclick="setQuickFilter('tet')" role="button" tabindex="0" aria-label="Toggle verified tetrahedral CN=4 filter">
        <span><strong style="color:#0369A1;">&#9670;</strong> = Verified 4-Coordinate Tetrahedral Motif (__COUNT_TET__ el: B, Si, P, Ge, As; Be, C, Al, Ti, V, Zn, Ga, Mo, Cd, In, Sn, W)</span>
        <span style="color:#0369A1;">Filter &#9670;</span>
      </div>
    `;
    box2.innerHTML = legHtml;
    grid.appendChild(box2);

    // Placeholders for Lanthanides (57-71) and Actinides (89-103)
    const phLan = document.createElement('div');
    phLan.className = 'placeholder-cell';
    phLan.style.gridColumn = 4;
    phLan.style.gridRow = 7;
    phLan.innerHTML = `57–71<span>* La–Lu</span>`;
    grid.appendChild(phLan);

    const phAct = document.createElement('div');
    phAct.className = 'placeholder-cell';
    phAct.style.gridColumn = 4;
    phAct.style.gridRow = 8;
    phAct.innerHTML = `89–103<span>** Ac–Lr</span>`;
    grid.appendChild(phAct);

    // Row labels for Lanthanides & Actinides
    const lblLan = document.createElement('div');
    lblLan.className = 'series-row-label';
    lblLan.style.gridRow = 10;
    lblLan.innerHTML = `* Lanthanides<span style="font-size:10px;color:#475569;">(57–71)</span>`;
    grid.appendChild(lblLan);

    const lblAct = document.createElement('div');
    lblAct.className = 'series-row-label';
    lblAct.style.gridRow = 11;
    lblAct.innerHTML = `** Actinides<span style="font-size:10px;color:#475569;">(89–103)</span>`;
    grid.appendChild(lblAct);

    // Render all 118 Element Cells
    ELEMENTS.forEach(el => {
      const cell = document.createElement('div');
      const z = el.atomic_number;
      let col, row;
      if (z >= 57 && z <= 71) {
        col = 4 + (z - 57);
        row = 10;
      } else if (z >= 89 && z <= 103) {
        col = 4 + (z - 89);
        row = 11;
      } else {
        col = el.group + 1;
        row = el.period + 1;
      }

      cell.id = `el-cell-${z}`;
      cell.dataset.z = z;
      cell.style.gridColumn = col;
      cell.style.gridRow = row;
      cell.setAttribute('role', 'button');
      cell.tabIndex = 0;
      cell.onclick = () => openDrawer(z);

      updateCellAppearance(cell, el);
      grid.appendChild(cell);
    });
    updateHeatmapLegend();
  }

  function heatColor(ratio, rgbLow, rgbHigh) {
    const r = Math.round(rgbLow[0] + (rgbHigh[0] - rgbLow[0]) * ratio);
    const g = Math.round(rgbLow[1] + (rgbHigh[1] - rgbLow[1]) * ratio);
    const b = Math.round(rgbLow[2] + (rgbHigh[2] - rgbLow[2]) * ratio);
    return `rgb(${r}, ${g}, ${b})`;
  }

  function updateHeatmapLegend() {
    const bar = document.getElementById('heatmapLegendBar');
    if (!bar) return;
    if (activeColorMode === 'role') {
      bar.style.display = 'none';
      bar.innerHTML = '';
      return;
    }
    const specs = {
      systems: {
        title: 'System Frequency Heatmap (sqrt scale)',
        provHtml: '<span class="dp-pill dp-real">&#9679; Real Data</span>',
        grad: 'linear-gradient(90deg, rgb(254,243,199) 0%, rgb(245,158,11) 100%)',
        min: '1 sys',
        mid: `${Math.max(2, Math.round(__MAX_OCC__ / 4))} sys`,
        max: `__MAX_OCC__ sys`,
        naColor: '#FFFFFF',
        naLabel: '0 sys (White)'
      },
      score: {
        title: 'Amorphous Induction Score S_i (0–100)',
        provHtml: '<span class="dp-pill dp-model">&#9679; Model Estimate</span>',
        grad: 'linear-gradient(90deg, rgb(224,242,254) 0%, rgb(56,189,248) 100%)',
        min: '0.0',
        mid: '50.0',
        max: '100.0',
        naColor: '#FFFFFF',
        naLabel: 'Unreported'
      },
      tg: {
        title: 'Mean Glass Transition Temperature Tg (K)',
        provHtml: '<span class="dp-pill dp-real">&#9679; Real Data</span>',
        grad: 'linear-gradient(90deg, rgb(254,249,195) 0%, rgb(248,113,113) 100%)',
        min: '200 K',
        mid: '700 K',
        max: '1200+ K',
        naColor: '#F1F5F9',
        naLabel: 'Tg: N/A'
      },
      rc: {
        title: 'Min Critical Cooling Rate log10(Rc) [K/s]',
        provHtml: '<span class="dp-pill dp-real">&#9679; Real Data (logRc=)</span> <span class="dp-pill dp-model">&#9679; Model Estimate (est. logRc=)</span>',
        grad: 'linear-gradient(90deg, rgb(167,243,208) 0%, rgb(245,158,11) 100%)',
        min: '-2 (Bulk BMG)',
        mid: '+4 (Ribbon)',
        max: '+10 (Vapor)',
        naColor: '#F1F5F9',
        naLabel: 'Rc: N/A'
      },
      tet_frac: {
        title: 'Tetrahedral CN=4 System Fraction',
        provHtml: '<span class="dp-pill dp-real">&#9679; Real Data</span>',
        grad: 'linear-gradient(90deg, rgb(224,231,255) 0%, rgb(129,140,248) 100%)',
        min: '0%',
        mid: '50%',
        max: '100%',
        naColor: '#FFFFFF',
        naLabel: 'Non-CN=4'
      }
    };
    const sp = specs[activeColorMode];
    if (!sp) {
      bar.style.display = 'none';
      return;
    }
    bar.style.display = 'flex';
    bar.innerHTML = `
      <strong style="color:#0F172A;white-space:nowrap;">${sp.title}:</strong>
      ${sp.provHtml}
      <div class="heatmap-scale-wrap">
        <span style="font-weight:800;white-space:nowrap;">${sp.min}</span>
        <div class="heatmap-grad-bar" style="background:${sp.grad};"></div>
        <span style="font-weight:700;color:#475569;white-space:nowrap;">mid ${sp.mid}</span>
        <span style="font-weight:800;white-space:nowrap;">${sp.max}</span>
      </div>
      <span class="heatmap-na-swatch">
        <span class="heatmap-na-box" style="background:${sp.naColor};"></span>
        <span>${sp.naLabel}</span>
      </span>
    `;
  }

  function updateCellAppearance(cell, el) {
    const isRad = el.radioactive ? ' radioactive' : '';
    let fillClass = `fill-${el.fill_mode}`;
    let bgHex = el.color_hex;
    let borderHex = el.border_hex;
    let metricText = '';
    const sysFreq = el.system_frequency ?? el.frequency ?? 0;
    const tetFrac = el.tetrahedral_fraction ?? el.tetrahedral_ratio ?? 0;
    const shortCn = el.short_cn_label || 'CN=4';

    if (el.occurrence_count > 0) {
      metricText = `${shortCn} \u00b7 N=${el.occurrence_count}`;
    } else {
      metricText = String(el.atomic_mass);
    }

    if (activeColorMode === 'systems') {
      if (el.occurrence_count > 0) {
        const ratio = Math.min(1, Math.sqrt(el.occurrence_count / __MAX_OCC__.0));
        bgHex = heatColor(ratio, [254, 243, 199], [245, 158, 11]);
        borderHex = '#B45309';
        fillClass = 'fill-full';
        metricText = `${el.occurrence_count} sys (${(sysFreq * 100).toFixed(1)}%)`;
      } else {
        fillClass = 'fill-none';
      }
    } else if (activeColorMode === 'score') {
      const scVal = Number(el.amorphous_induction_score || 0);
      if (el.occurrence_count > 0) {
        const ratio = Math.min(1, Math.max(0, scVal / 100.0));
        bgHex = heatColor(ratio, [224, 242, 254], [56, 189, 248]);
        borderHex = '#0369A1';
        fillClass = 'fill-full';
        metricText = `Si=${scVal.toFixed(1)}`;
      } else {
        fillClass = 'fill-none';
      }
    } else if (activeColorMode === 'tg') {
      const tg = el.gfa_summary && el.gfa_summary.mean_tg_K;
      if (tg !== null && tg !== undefined) {
        const ratio = Math.min(1, Math.max(0, (Number(tg) - 200) / 1000.0));
        bgHex = heatColor(ratio, [254, 249, 195], [248, 113, 113]);
        borderHex = '#B91C1C';
        fillClass = 'fill-full';
        metricText = `Tg~${Math.round(Number(tg))} K`;
      } else if (el.occurrence_count > 0) {
        bgHex = '#F1F5F9';
        borderHex = '#94A3B8';
        fillClass = 'fill-full';
        metricText = 'Tg: N/A';
      } else {
        fillClass = 'fill-none';
      }
    } else if (activeColorMode === 'rc') {
      const rc = el.gfa_summary && el.gfa_summary.min_log10_rc_K_per_s;
      if (rc !== null && rc !== undefined) {
        const ratio = Math.min(1, Math.max(0, (Number(rc) + 2.0) / 12.0));
        bgHex = heatColor(ratio, [167, 243, 208], [245, 158, 11]);
        borderHex = ratio < 0.5 ? '#059669' : '#D97706';
        fillClass = 'fill-full';
        metricText = `${hasMeasuredMinRc(el) ? 'logRc=' : 'est. logRc='}${Number(rc).toFixed(1)}`;
      } else if (el.occurrence_count > 0) {
        bgHex = '#F1F5F9';
        borderHex = '#94A3B8';
        fillClass = 'fill-full';
        metricText = 'Rc: N/A';
      } else {
        fillClass = 'fill-none';
      }
    } else if (activeColorMode === 'tet_frac') {
      if (el.has_tetrahedral_motif && el.tetrahedral_count > 0) {
        const ratio = Math.min(1, tetFrac);
        bgHex = heatColor(ratio, [224, 231, 255], [129, 140, 248]);
        borderHex = '#4338CA';
        fillClass = 'fill-full';
        metricText = `CN4: ${el.tetrahedral_count}/${el.occurrence_count}`;
      } else {
        fillClass = 'fill-none';
      }
    }

    const auditFlaggedSys = (el.verified_systems || []).filter(s => Boolean(getCurveAuditFlag(s)));
    const auditTip = auditFlaggedSys.length
      ? `Curve audit advisory: ${auditFlaggedSys.map(s => s.formula).join(', ')}`
      : '';
    cell.className = `el-cell ${fillClass}${isRad}`;
    cell.style.setProperty('--cell-bg', bgHex);
    cell.style.setProperty('--cell-border', borderHex);
    cell.setAttribute(
      'aria-label',
      `${el.name} (${el.symbol}), Z=${el.atomic_number}, ${el.short_role_label}, ${el.occurrence_count} verified systems${el.radioactive ? ', radioactive' : ''}${auditFlaggedSys.length ? ', curve audit advisory' : ''}`
    );

    const radBadge = el.radioactive ? ` <span title="Radioactive element" aria-hidden="true">&#9762;</span>` : '';
    const auditBadge = auditFlaggedSys.length
      ? `<span class="el-audit-badge" title="${escapeHtml(auditTip)}" style="color:#B45309;font-size:10px;font-weight:900;margin-right:2px;" aria-label="${escapeHtml(auditTip)}">&#9888;</span>`
      : '';
    const tetBadge = el.has_tetrahedral_motif
      ? `<span class="el-tet-badge" title="Verified 4-Coordinate Tetrahedral Network Motif (CN=4)">&#9670;</span>`
      : '';
    const topRightBadges = (auditBadge || tetBadge) ? `<span style="display:inline-flex;align-items:center;gap:1px;">${auditBadge}${tetBadge}</span>` : `<span></span>`;
    cell.innerHTML = `
      <div class="el-top">
        <span class="el-z">${el.atomic_number}${radBadge}</span>
        ${topRightBadges}
      </div>
      <div class="el-sym">${el.symbol}</div>
      <div class="el-role">${el.short_role_label}</div>
      <div class="el-metric">${metricText}</div>
    `;
  }

  function hasGlobalSystemFilters() {
    return filterState.tetOnly || filterState.classes.size > 0 || filterState.regimes.size > 0;
  }

  function doesSystemMatchGlobalFilters(s) {
    if (filterState.classes.size > 0 && !filterState.classes.has(s.material_class)) return false;
    if (filterState.regimes.size > 0 && !filterState.regimes.has(s.synthesis_regime || 'bulk_melt_quenched')) return false;
    if (filterState.tetOnly) {
      const stf = Number(s.system_tetrahedral_flag ?? s.tetrahedral_coordination_flag ?? s.tetrahedral_flag ?? 0);
      if (stf <= 0) return false;
    }
    return true;
  }

  function doesSystemMatchSearch(s, q) {
    if (!q) return true;
    const coordEnv = s.coordination_environment || s.local_coordination || '';
    const regLbl = s.synthesis_regime_label || '';
    const srcRef = s.source_reference || s.reference_citation || '';
    return (
      (s.formula && s.formula.toLowerCase().includes(q)) ||
      (s.raw_formula && s.raw_formula.toLowerCase().includes(q)) ||
      (s.material_class && s.material_class.toLowerCase().includes(q)) ||
      coordEnv.toLowerCase().includes(q) ||
      regLbl.toLowerCase().includes(q) ||
      (s.reference_doi && s.reference_doi.toLowerCase().includes(q)) ||
      (s.foundational_theory_doi && s.foundational_theory_doi.toLowerCase().includes(q)) ||
      srcRef.toLowerCase().includes(q) ||
      (s.paper_title && s.paper_title.toLowerCase().includes(q)) ||
      (s.verification_method && s.verification_method.toLowerCase().includes(q))
    );
  }

  function applyFilters() {
    const q = searchQuery.trim().toLowerCase();
    const hasSysCrit = filterState.classes.size > 0 || filterState.regimes.size > 0;

    ELEMENTS.forEach(el => {
      const cell = document.getElementById(`el-cell-${el.atomic_number}`);
      if (!cell) return;

      const catCodeVal = el.category_code || el.amorphous_category_key || '';
      const catTitleVal = el.category_title || el.amorphous_category_label || '';

      let passFill = filterState.fill === 'all' || el.fill_mode === filterState.fill;
      let passCat = filterState.cats.size === 0 || filterState.cats.has(catCodeVal);

      const matchBasic = q
        ? (
            el.symbol.toLowerCase() === q ||
            el.symbol.toLowerCase().includes(q) ||
            el.name.toLowerCase().includes(q) ||
            String(el.atomic_number) === q ||
            catTitleVal.toLowerCase().includes(q) ||
            (el.short_role_label && el.short_role_label.toLowerCase().includes(q))
          )
        : true;

      let passFilterAndSearch = false;
      if (passFill && passCat) {
        if (!hasSysCrit) {
          const passTet = !filterState.tetOnly || Boolean(el.has_tetrahedral_motif);
          if (passTet) {
            if (!q) {
              passFilterAndSearch = true;
            } else {
              const matchSystem = (el.verified_systems || []).some(s => doesSystemMatchSearch(s, q));
              passFilterAndSearch = matchBasic || matchSystem;
            }
          }
        } else {
          if (!filterState.tetOnly || Boolean(el.has_tetrahedral_motif)) {
            passFilterAndSearch = (el.verified_systems || []).some(s => {
              if (!doesSystemMatchGlobalFilters(s)) return false;
              if (!q) return true;
              return matchBasic || doesSystemMatchSearch(s, q);
            });
          }
        }
      }

      if (passFilterAndSearch) {
        cell.classList.remove('dimmed');
      } else {
        cell.classList.add('dimmed');
      }
    });

    const hasAnyFilter =
      filterState.fill !== 'all' ||
      filterState.tetOnly ||
      filterState.cats.size > 0 ||
      filterState.classes.size > 0 ||
      filterState.regimes.size > 0;

    // Update active state on toolbar buttons & legend items
    document.querySelectorAll('.filter-btn').forEach(btn => {
      const df = btn.dataset.filter;
      if (!df) return;
      let isAct = false;
      if (df === 'all') isAct = !hasAnyFilter;
      else if (df === 'full' || df === 'half' || df === 'none') isAct = filterState.fill === df;
      else if (df === 'tet') isAct = filterState.tetOnly;
      else if (df.startsWith('class:')) isAct = filterState.classes.has(df.slice(6));
      else if (df.startsWith('regime:')) isAct = filterState.regimes.has(df.slice(7));
      btn.classList.toggle('active', isAct);
      btn.setAttribute('aria-pressed', isAct ? 'true' : 'false');
    });

    const secCount = filterState.classes.size + filterState.regimes.size;
    const moreBadge = document.getElementById('moreFiltersBadge');
    const moreBtn = document.getElementById('btnMoreFilters');
    if (moreBadge) {
      moreBadge.textContent = String(secCount);
      moreBadge.style.display = secCount > 0 ? 'inline-flex' : 'none';
    }
    if (moreBtn) moreBtn.classList.toggle('active', secCount > 0);

    document.querySelectorAll('.legend-item').forEach(item => {
      const isAct = filterState.cats.has(item.dataset.cat);
      item.classList.toggle('active', isAct);
      item.setAttribute('aria-pressed', isAct ? 'true' : 'false');
    });

    document.querySelectorAll('.fm-row').forEach(row => {
      const df = row.dataset.filter;
      const isAct = df ? (filterState.fill === df) : false;
      row.setAttribute('aria-pressed', isAct ? 'true' : 'false');
    });

    document.querySelectorAll('.legend-footer').forEach(lf => {
      lf.setAttribute('aria-pressed', filterState.tetOnly ? 'true' : 'false');
    });

    const kpiStates = {
      all: !hasAnyFilter,
      full: filterState.fill === 'full',
      half: filterState.fill === 'half',
      tet: filterState.tetOnly,
      none: filterState.fill === 'none'
    };
    Object.keys(kpiStates).forEach(k => {
      const pill = document.getElementById(`kpi-${k}`);
      if (pill) {
        pill.classList.toggle('active-filter', kpiStates[k]);
        pill.setAttribute('aria-pressed', kpiStates[k] ? 'true' : 'false');
      }
    });

    const drawerEl = document.getElementById('inspectionDrawer');
    if (drawerEl && drawerEl.classList.contains('open') && currentElement) {
      renderElementSystems();
      renderElementStructureTab(currentElement);
    }
  }

  // =========================================================================
  // CSV & BIBTEX EXPORTS (CATALOG & PER-ELEMENT)
  // =========================================================================
  function csvCell(val) {
    const s = val === null || val === undefined ? '' : String(val);
    return `"${s.replace(/"/g, '""')}"`;
  }

  function triggerDownload(filename, content, mimeType) {
    const blob = new Blob([content], { type: mimeType });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
    setTimeout(() => URL.revokeObjectURL(url), 500);
  }

  function getFilteredCatalogSystems() {
    const q = searchQuery.trim().toLowerCase();
    return ALL_SYSTEMS_LIST.filter(sys => {
      if (filterState.fill !== 'all') {
        const hasFill = sys.elements.some(sym => {
          const el = ELEM_BY_SYM[sym.toLowerCase()];
          return el && el.fill_mode === filterState.fill;
        });
        if (!hasFill) return false;
      }
      if (filterState.cats.size > 0) {
        const hasCat = sys.elements.some(sym => {
          const el = ELEM_BY_SYM[sym.toLowerCase()];
          if (!el) return false;
          const catCodeVal = el.category_code || el.amorphous_category_key || '';
          return filterState.cats.has(catCodeVal);
        });
        if (!hasCat) return false;
      }
      if (filterState.tetOnly && Number(sys.system_tetrahedral_flag || 0) <= 0) {
        return false;
      }
      if (filterState.classes.size > 0 && !filterState.classes.has(sys.material_class)) {
        return false;
      }
      if (filterState.regimes.size > 0 && !filterState.regimes.has(sys.synthesis_regime)) {
        return false;
      }
      if (!q) return true;
      const inSys = doesSystemMatchSearch(sys, q);
      const inElem = sys.elements.some(sym => {
        const el = ELEM_BY_SYM[sym.toLowerCase()];
        return el && (el.symbol.toLowerCase().includes(q) || el.name.toLowerCase().includes(q));
      });
      return inSys || inElem;
    });
  }

  function systemsToCSV(systems) {
    const header = ['formula','raw_formula','material_class','synthesis_regime','tg_K','tx_K','delta_tx_K','log10_rc','reference_doi','foundational_theory_doi','source_reference','rc_provenance'];
    const rows = [header.join(',')];
    systems.forEach(s => {
      const logRc = s.log10_rc ?? s.estimated_log10_rc_K_per_s ?? '';
      rows.push([
        csvCell(s.formula),
        csvCell(s.raw_formula || s.formula),
        csvCell(s.material_class || ''),
        csvCell(s.synthesis_regime || ''),
        csvCell(s.tg_K ?? ''),
        csvCell(s.tx_K ?? ''),
        csvCell(s.delta_tx_K ?? ''),
        csvCell(logRc),
        csvCell(s.reference_doi || ''),
        csvCell(s.foundational_theory_doi || ''),
        csvCell(s.source_reference || s.reference_citation || ''),
        csvCell(s.rc_provenance || '')
      ].join(','));
    });
    return '\uFEFF' + rows.join('\n');
  }

  function systemsToBibTeX(systems) {
    const byDoi = {};
    systems.forEach(s => {
      const doi = (s.reference_doi || '').trim();
      if (doi && !byDoi[doi]) {
        byDoi[doi] = {
          doi,
          ref: s.source_reference || s.reference_citation || '',
          title: s.paper_title || '',
          formula: s.formula || ''
        };
      }
      const tDoi = (s.foundational_theory_doi || '').trim();
      if (tDoi && !byDoi[tDoi]) {
        byDoi[tDoi] = {
          doi: tDoi,
          ref: s.foundational_theory_reference || 'Foundational Amorphous Physics Reference',
          title: '',
          formula: s.formula || ''
        };
      }
    });
    const entries = Object.values(byDoi).map((item, idx) => {
      const cleanKey = item.doi.replace(/[^a-zA-Z0-9]+/g, '_').replace(/^_+|_+$/g, '').slice(0, 36) || `ref_${idx + 1}`;
      const yearMatch = item.ref.match(/\b(19|20)\d{2}\b/);
      const year = yearMatch ? yearMatch[0] : '2024';
      const authorPart = item.ref.split(',')[0].replace(/[{}"]/g, '').trim() || 'AmorphousCatalog';
      const titleMatch = item.ref.match(/[""]([^""]+)[""]/);
      const title = (item.title || (titleMatch ? titleMatch[1] : `${item.formula} Amorphous Material Verification`)).replace(/[{}]/g, '');
      return `@article{${cleanKey},\n  author = {${authorPart}},\n  title = {${title}},\n  year = {${year}},\n  doi = {${item.doi}},\n  url = {https://doi.org/${item.doi}},\n  note = {${item.ref.replace(/[{}]/g, '')}}\n}`;
    });
    return entries.join('\n\n') + '\n';
  }

  window.exportCatalogCSV = function() {
    const list = getFilteredCatalogSystems();
    triggerDownload('amorphous_catalog_filtered.csv', systemsToCSV(list), 'text/csv;charset=utf-8;');
  };

  window.exportCatalogBibTeX = function() {
    const list = getFilteredCatalogSystems();
    triggerDownload('amorphous_catalog_citations.bib', systemsToBibTeX(list), 'application/x-bibtex;charset=utf-8;');
  };

  function getFilteredElementSystems() {
    const el = currentElement;
    if (!el) return [];
    const q = (document.getElementById('sysSearchInput')?.value || '').trim().toLowerCase();
    return (el.verified_systems || []).filter(s => {
      if (!doesSystemMatchGlobalFilters(s)) return false;
      return doesSystemMatchSearch(s, q);
    });
  }

  window.exportElementCSV = function() {
    if (!currentElement) return;
    const list = getFilteredElementSystems();
    triggerDownload(`${currentElement.symbol}_amorphous_systems.csv`, systemsToCSV(list), 'text/csv;charset=utf-8;');
  };

  window.exportElementBibTeX = function() {
    if (!currentElement) return;
    const list = getFilteredElementSystems();
    triggerDownload(`${currentElement.symbol}_amorphous_citations.bib`, systemsToBibTeX(list), 'application/x-bibtex;charset=utf-8;');
  };

  window.setQuickFilter = function(f) {
    if (f === 'all') {
      filterState.fill = 'all';
      filterState.tetOnly = false;
      filterState.cats.clear();
      filterState.classes.clear();
      filterState.regimes.clear();
    } else if (f === 'full' || f === 'half' || f === 'none') {
      filterState.fill = (filterState.fill === f) ? 'all' : f;
      if (filterState.fill === 'none') {
        filterState.tetOnly = false;
        filterState.cats.clear();
        filterState.classes.clear();
        filterState.regimes.clear();
      }
    } else if (f === 'tet') {
      filterState.tetOnly = !filterState.tetOnly;
      if (filterState.tetOnly && filterState.fill === 'none') {
        filterState.fill = 'all';
      }
    } else if (f.startsWith('cat:')) {
      const cat = f.slice(4);
      if (filterState.cats.has(cat)) filterState.cats.delete(cat);
      else filterState.cats.add(cat);
      if (filterState.cats.size > 0 && filterState.fill === 'none') filterState.fill = 'all';
    } else if (f.startsWith('class:')) {
      const cls = f.slice(6);
      if (filterState.classes.has(cls)) filterState.classes.delete(cls);
      else filterState.classes.add(cls);
      if (filterState.classes.size > 0 && filterState.fill === 'none') filterState.fill = 'all';
    } else if (f.startsWith('regime:')) {
      const reg = f.slice(7);
      if (filterState.regimes.has(reg)) filterState.regimes.delete(reg);
      else filterState.regimes.add(reg);
      if (filterState.regimes.size > 0 && filterState.fill === 'none') filterState.fill = 'all';
    }
    applyFilters();
  };

  window.clearGlobalFilters = function() {
    filterState.tetOnly = false;
    filterState.classes.clear();
    filterState.regimes.clear();
    applyFilters();
  };

  window.setColorMode = function(mode) {
    activeColorMode = mode;
    const modeSel = document.getElementById('colorModeSelect');
    if (modeSel && modeSel.value !== mode) modeSel.value = mode;
    ELEMENTS.forEach(el => {
      const cell = document.getElementById(`el-cell-${el.atomic_number}`);
      if (cell) updateCellAppearance(cell, el);
    });
    updateHeatmapLegend();
    applyFilters();
  };

  window.handleSearch = function(val) {
    searchQuery = val || '';
    const clearBtn = document.getElementById('searchClearBtn');
    if (clearBtn) clearBtn.style.display = searchQuery ? 'block' : 'none';
    applyFilters();
  };

  window.clearSearch = function() {
    const inp = document.getElementById('searchInput');
    if (inp) inp.value = '';
    handleSearch('');
  };

  // =========================================================================
  // SLIDE-OUT INSPECTION DRAWER
  // =========================================================================
  window.openDrawer = function(zOrSym) {
    let el = typeof zOrSym === 'number' ? ELEM_BY_Z[zOrSym] : ELEM_BY_SYM[String(zOrSym).toLowerCase()];
    if (!el) return;
    currentElement = el;

    document.querySelectorAll('.el-cell.selected').forEach(c => c.classList.remove('selected'));
    const activeCell = document.getElementById(`el-cell-${el.atomic_number}`);
    if (activeCell) activeCell.classList.add('selected');

    // Header Badge
    const badge = document.getElementById('drawerBadge');
    badge.className = `drawer-el-badge fill-${el.fill_mode}`;
    badge.style.setProperty('--cell-bg', el.color_hex);
    badge.style.setProperty('--cell-border', el.border_hex);
    if (el.fill_mode === 'full') {
      badge.style.background = el.color_hex;
    } else if (el.fill_mode === 'none') {
      badge.style.background = '#FFFFFF';
    } else {
      badge.style.background = '';
    }
    badge.style.borderColor = el.border_hex;

    document.getElementById('drawerZ').textContent = el.atomic_number;
    document.getElementById('drawerTet').style.display = el.has_tetrahedral_motif ? 'inline' : 'none';
    document.getElementById('drawerSym').textContent = el.symbol;
    document.getElementById('drawerMass').textContent = el.atomic_mass;
    document.getElementById('drawerName').textContent = `${el.name} (${el.symbol})`;

    const fillTag = document.getElementById('drawerFillTag');
    fillTag.className = `fill-mode-tag ${el.fill_mode}`;
    if (el.fill_mode === 'full') {
      fillTag.textContent = 'FULL COLOR • Makes Amorphous Phase Possible';
    } else if (el.fill_mode === 'half') {
      fillTag.textContent = 'HALF COLOR • In Reported Amorphous Systems';
    } else {
      fillTag.textContent = 'WHITE • Unreported in Amorphous Catalog';
    }

    const catTitleVal = el.category_title || el.amorphous_category_label || '';
    const shortCn = el.short_cn_label || 'CN=4';
    const subMetricStr = el.occurrence_count > 0 ? `${shortCn} \u00b7 N=${el.occurrence_count} Verified Systems` : '0 Verified Systems in Catalog';
    document.getElementById('drawerRoleSub').textContent = `${catTitleVal} \u2022 ${subMetricStr}`;
    document.getElementById('tabBtnSystems').textContent = `2. Verified Systems (${el.occurrence_count})`;
    const tabBtnStruct = document.getElementById('tabBtnStructure');
    if (tabBtnStruct) {
      tabBtnStruct.textContent = `3. Structure: S(Q) & g(r) (${el.occurrence_count})`;
    }

    // Tab 1: Overview & 3D Motif
    const m3d = el.motif_3d || {};
    const motifLabel = m3d.motif_label || m3d.title || 'Local Coordination Motif';
    const motifCoord = m3d.typical_coordination || m3d.coordination_number || '';
    const motifProto = m3d.prototype_unit || m3d.bond_angle || '';
    const motifDesc = m3d.description || m3d.geometry_summary || '';
    document.getElementById('motifTitle').textContent = motifLabel;
    document.getElementById('motifCoord').textContent = `${motifCoord} \u2022 Angles: ${motifProto}`;
    document.getElementById('motifCaption').innerHTML = `<strong>${escapeHtml(el.symbol)} Local Structure:</strong> ${escapeHtml(motifDesc)}`;

    const sc = document.getElementById('overviewScorecard');
    const sysFreq = el.system_frequency ?? el.frequency ?? 0;
    const tetFrac = el.tetrahedral_fraction ?? el.tetrahedral_ratio ?? 0;
    const partnerDiv = el.partner_diversity ?? el.unique_partner_elements ?? 0;
    const indScore = Number(el.amorphous_induction_score || 0);
    const indRank = el.induction_rank ? `Rank #${el.induction_rank}` : 'Unranked';
    const gfa = el.gfa_summary || {};
    const tgVal = gfa.mean_tg_K !== null && gfa.mean_tg_K !== undefined ? `${Math.round(Number(gfa.mean_tg_K))} K` : '—';
    const rcVal = gfa.min_log10_rc_K_per_s !== null && gfa.min_log10_rc_K_per_s !== undefined
      ? `${hasMeasuredMinRc(el) ? 'log<sub>10</sub>R<sub>c</sub>=' : 'est. log<sub>10</sub>R<sub>c</sub>='}${Number(gfa.min_log10_rc_K_per_s).toFixed(1)} K/s`
      : 'No Rc data';
    const activeCount = (DATA.metadata && DATA.metadata.active_amorphous_elements) || __COUNT_ACTIVE__;

    const rcIsMeas = hasMeasuredMinRc(el);
    const rcProvPill = gfa.min_log10_rc_K_per_s !== null && gfa.min_log10_rc_K_per_s !== undefined
      ? (rcIsMeas ? '<span class="dp-pill dp-real">&#9679; Real Data</span>' : '<span class="dp-pill dp-model">&#9679; Model Estimate</span>')
      : '';
    sc.innerHTML = `
      <div class="metric-box">
        <div class="m-lbl" style="display:flex;justify-content:space-between;align-items:center;gap:4px;"><span>Primary Coordination</span><span class="dp-pill dp-real">&#9679; Real Data</span></div>
        <div class="m-val" style="color:#0369A1;">${el.occurrence_count > 0 ? escapeHtml(shortCn) : '—'}</div>
        <div class="m-sub">${escapeHtml(motifCoord || el.short_role_label)}</div>
      </div>
      <div class="metric-box">
        <div class="m-lbl" style="display:flex;justify-content:space-between;align-items:center;gap:4px;"><span>Verified Systems (N)</span><span class="dp-pill dp-real">&#9679; Real Data</span></div>
        <div class="m-val">${el.occurrence_count} <span style="font-size:12px;font-weight:700;color:#64748B;">/ ${(DATA.metadata && DATA.metadata.total_verified_amorphous_systems) || __TOTAL_SYS__}</span></div>
        <div class="m-sub">${(sysFreq * 100).toFixed(1)}% of catalog &bull; ${el.tetrahedral_count} CN=4 (${(tetFrac * 100).toFixed(0)}%)</div>
      </div>
      <div class="metric-box">
        <div class="m-lbl" style="display:flex;justify-content:space-between;align-items:center;gap:4px;"><span>Induction Score S<sub>i</sub></span><span class="dp-pill dp-model">&#9679; Model Estimate</span></div>
        <div class="m-val" style="color:#4F46E5;">${indScore.toFixed(1)} <span style="font-size:11.5px;font-weight:700;color:#64748B;">/ 100</span></div>
        <div class="m-sub">${escapeHtml(indRank)} &bull; ${el.occurrence_count > 0 ? (el.fill_mode === 'half' ? 'Active Modifier/Cage' : 'Active Former/Host') : 'Unreported'}</div>
      </div>
      <div class="metric-box">
        <div class="m-lbl" style="display:flex;justify-content:space-between;align-items:center;gap:4px;"><span>Glass Transition / Cooling</span><span class="dp-pill dp-real">&#9679; Tg: Real Data</span></div>
        <div class="m-val">${escapeHtml(tgVal)}</div>
        <div class="m-sub">Mean Tg &bull; Min ${rcVal} ${rcProvPill}</div>
      </div>
      <div class="metric-box">
        <div class="m-lbl" style="display:flex;justify-content:space-between;align-items:center;gap:4px;"><span>Co-Occurring Elements</span><span class="dp-pill dp-real">&#9679; Real Data</span></div>
        <div class="m-val">${partnerDiv} <span style="font-size:12px;font-weight:700;color:#64748B;">/ ${activeCount}</span></div>
        <div class="m-sub">Chemical partner breadth</div>
      </div>
      <div class="metric-box">
        <div class="m-lbl" style="display:flex;justify-content:space-between;align-items:center;gap:4px;"><span>Cell Fill Mode</span><span class="dp-pill dp-real">&#9679; Real Data</span></div>
        <div class="m-val" style="text-transform:uppercase;">${escapeHtml(el.fill_mode)}</div>
        <div class="m-sub">${escapeHtml(el.short_role_label)}</div>
      </div>
    `;

    // Crystal-vs-Amorphous Advantage Callout
    const advWrap = document.getElementById('overviewAdvCallout');
    const elAdvs = el.amorphous_advantages || [];
    if (advWrap) {
      if (elAdvs.length > 0) {
        advWrap.innerHTML = `
          <div class="adv-callout-card">
            <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:6px;margin-bottom:6px;">
              <strong style="font-size:12px;color:#0369A1;display:inline-flex;align-items:center;gap:6px;flex-wrap:wrap;">&#9889; Crystal-vs-Amorphous Functional Advantage (${elAdvs.length} Benchmark${elAdvs.length > 1 ? 's' : ''}) <span class="dp-pill dp-real">&#9679; Real Data</span></strong>
              <button class="export-btn" style="padding:3px 8px;font-size:10.5px;" onclick="closeDrawer(); switchMainView('advantages');">Explore All Advantages &rarr;</button>
            </div>
            ${elAdvs.map(a => `
              <div style="background:#FFFFFF;border:1px solid #E2E8F0;border-radius:6px;padding:7px 9px;margin-top:5px;font-size:11.5px;">
                <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:5px;">
                  <strong>${escapeHtml(a.chemical_formula)} &mdash; ${escapeHtml(a.metric_name)}</strong>
                  <span class="adv-factor-pill">${escapeHtml(a.advantage_factor_label)}</span>
                </div>
                <div style="margin-top:3px;color:#334155;">
                  <strong>Amorphous:</strong> <span style="color:#0369A1;font-weight:800;">${escapeHtml(a.amorphous_value_display)}</span> vs.
                  <strong>Crystal:</strong> ${escapeHtml(a.crystalline_value_display)}
                </div>
                <div style="margin-top:3px;color:#475569;font-size:11px;">${escapeHtml(a.physical_mechanism)}</div>
                <a class="doi-link" href="https://doi.org/${escapeHtml(a.reference_doi)}" target="_blank" rel="noopener noreferrer">DOI: ${escapeHtml(a.reference_doi)} &nearr;</a>
              </div>
            `).join('')}
          </div>
        `;
      } else {
        advWrap.innerHTML = '';
      }
    }

    const cb = el.class_breakdown || {};
    const srb = el.synthesis_regime_breakdown || {};
    const rb = el.role_counts || {};
    document.getElementById('overviewBreakdown').innerHTML = `
      <div style="margin-bottom:8px;">
        <strong>Glass Class Distribution:</strong>
        Oxide: <strong>${cb['Oxide'] || 0}</strong> &bull;
        Chalcogenide: <strong>${cb['Chalcogenide'] || 0}</strong> &bull;
        Metallic Glass: <strong>${cb['Metallic Glass'] || 0}</strong> &bull;
        Covalent Network: <strong>${cb['Covalent Network'] || 0}</strong> &bull;
        Halide: <strong>${cb['Halide'] || 0}</strong>
      </div>
      <div style="margin-bottom:8px;">
        <strong>Synthesis Regime Breakdown:</strong>
        Bulk Melt-Quenched: <strong>${srb.bulk_melt_quenched || 0}</strong> &bull;
        Rapid-Quenched Ribbon / Levitated: <strong>${srb.rapid_quenched_ribbon || 0}</strong> &bull;
        Vapor / Thin-Film: <strong>${srb.vapor_thin_film || 0}</strong> &bull;
        Solid-State / Chemical: <strong>${srb.chemical_solid_state || 0}</strong>
      </div>
      <div style="margin-bottom:8px;">
        <strong>Crystal-Chemical Role Counts (` + "`material_elements`" + `):</strong>
        Network Former: <strong>${rb.network_former || 0}</strong> &bull;
        Intermediate: <strong>${rb.intermediate || 0}</strong> &bull;
        Modifier: <strong>${rb.modifier || 0}</strong> &bull;
        BMG Matrix/Cluster: <strong>${rb.metallic_glass_matrix || 0}</strong> &bull;
        Bridging Anion: <strong>${rb.bridging_anion || 0}</strong>
      </div>
      <div style="color:#475569;font-size:11.5px;">
        <strong>Structural Role Rationale:</strong> ${escapeHtml(el.category_derivation_rule || 'Unreported in verified inorganic amorphous catalog.')}
      </div>
    `;

    // Tab 2: Verified Systems
    const sysInput = document.getElementById('sysSearchInput');
    if (sysInput) sysInput.value = '';
    renderElementSystems();

    // Tab 3: Co-Occurrence & Correlations
    renderElementCorrelations(el);

    // Tab 4: Mechanism & Reference
    renderElementMechanism(el);

    // Tab 5: Diffraction, RDF & Rings
    renderElementStructureTab(el);

    // Open Drawer & Render 3D Scene
    document.getElementById('drawerBackdrop').classList.add('open');
    document.getElementById('inspectionDrawer').classList.add('open');
    const paneOverview = document.getElementById('pane-overview');
    if (paneOverview && paneOverview.classList.contains('active')) {
      initOrUpdate3DScene(el, 'canvasHolder');
    } else {
      clearThreeScene();
    }
  };

  window.closeDrawer = function() {
    document.getElementById('drawerBackdrop').classList.remove('open');
    document.getElementById('inspectionDrawer').classList.remove('open');
    clearThreeScene();
  };

  window.openGuideModal = function() {
    const m = document.getElementById('modalGuide');
    if (m) m.classList.add('open');
  };

  window.closeGuideModal = function() {
    const m = document.getElementById('modalGuide');
    if (m) m.classList.remove('open');
  };

  window.switchTab = function(tabId) {
    document.querySelectorAll('.drawer-tab').forEach(btn => {
      btn.classList.toggle('active', btn.dataset.tab === tabId);
    });
    document.querySelectorAll('.tab-pane').forEach(pane => {
      pane.classList.toggle('active', pane.id === `pane-${tabId}`);
    });
    if (tabId !== 'overview') {
      pauseThreeAnimation();
    } else if (currentElement) {
      setTimeout(() => {
        if (threeState.renderer && threeState.containerId === 'canvasHolder') {
          resumeThreeAnimation();
        } else {
          initOrUpdate3DScene(currentElement, 'canvasHolder');
        }
      }, 30);
    }
  };
  window.switchDrawerTab = window.switchTab;

  window.inspectSystemStructure = function(sysIdxOrFormula) {
    switchTab('structure');
    const systems = (currentElement && currentElement.verified_systems) || [];
    let idx = 0;
    if (typeof sysIdxOrFormula === 'string' && isNaN(Number(sysIdxOrFormula))) {
      const found = systems.findIndex(s => s.formula === sysIdxOrFormula || s.raw_formula === sysIdxOrFormula);
      idx = found >= 0 ? found : 0;
    } else {
      idx = Number(sysIdxOrFormula) || 0;
    }
    const sel = document.getElementById('structSysSelect');
    if (sel) {
      const hasOpt = Array.from(sel.options).some(o => o.value === String(idx));
      if (!hasOpt && sel.options.length > 0) {
        idx = Number(sel.options[0].value) || 0;
      }
      sel.value = String(idx);
    }
    renderElementStructurePlots(idx);
  };

  window.renderElementSystems = function() {
    const el = currentElement;
    const container = document.getElementById('drawerSystemsList');
    if (!el || !container) return;

    const q = (document.getElementById('sysSearchInput')?.value || '').trim().toLowerCase();
    const allSys = (el.verified_systems || []).map((s, idx) => ({ s, origIdx: idx }));
    const globalMatches = allSys.filter(({ s }) => doesSystemMatchGlobalFilters(s));
    const systems = globalMatches.filter(({ s }) => doesSystemMatchSearch(s, q));

    const globalActive = hasGlobalSystemFilters();
    const filterBanner = (globalActive && globalMatches.length < allSys.length)
      ? `<div class="prose-card" style="padding:7px 11px;font-size:11.5px;background:#F0F9FF;border-color:#BAE6FD;display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;margin-bottom:8px;">
           <span>Filtered by active toolbar filters: showing <strong>${globalMatches.length}</strong> of <strong>${allSys.length}</strong> systems for ${el.symbol}.</span>
           <button class="export-btn" style="padding:2px 8px;font-size:10.5px;" onclick="clearGlobalFilters()">Clear global filters</button>
         </div>`
      : '';

    if (systems.length === 0) {
      container.innerHTML = `${filterBanner}<div class="prose-card">No verified inorganic amorphous systems matching filter for <strong>${el.name} (${el.symbol})</strong>.</div>`;
      return;
    }

    container.innerHTML = filterBanner + systems.map(({ s, origIdx }) => {
      const clsKey = s.material_class.split(' ')[0];
      const isTet = (s.tetrahedral_coordination_flag ?? s.tetrahedral_flag ?? 0) > 0;
      const tetTag = isTet
        ? `<span style="color:#0369A1;font-size:11px;font-weight:800;">&#9670; CN=4</span>`
        : '';
      const rawNote = (s.raw_formula && s.raw_formula !== s.formula)
        ? `<span style="font-size:11px;font-weight:600;color:#64748B;">(${escapeHtml(s.raw_formula)})</span>`
        : '';
      const convNote = s.crystalline_conversion_note || s.notes || '';
      const convHtml = convNote
        ? `<div style="margin-top:4px;font-size:11px;color:#0F766E;background:#F0FDFA;padding:4px 7px;border-radius:4px;border:1px solid #99F6E4;"><strong>Amorphization Benchmark:</strong> ${escapeHtml(convNote)}</div>`
        : '';
      const auditFlagReason = getCurveAuditFlag(s);
      const auditFlagHtml = auditFlagReason
        ? `<div style="margin-top:4px;font-size:11px;color:#92400E;background:#FFFBEB;padding:4px 7px;border-radius:4px;border:1px solid #FCD34D;"><strong>&#9888;&#65039; Curve Audit Advisory:</strong> ${escapeHtml(auditFlagReason)}</div>`
        : '';
      const elRole = s.element_role || s.structural_role || '';
      const coordEnv = s.coordination_environment || s.local_coordination || '';
      const regLabel = s.synthesis_regime_label || 'Bulk Melt-Quenched Glass / BMG';
      const srcRef = s.source_reference || s.reference_citation || '';
      const doiUrl = s.doi_url || (s.reference_doi && s.reference_doi.startsWith('http') ? s.reference_doi : `https://doi.org/${s.reference_doi}`);
      const scSq = (s.structural_characterization && s.structural_characterization.diffraction_sq) || {};
      const isFdpSys = scSq.has_fsdp !== undefined ? scSq.has_fsdp : (s.material_class !== 'Metallic Glass');
      const peakLbl = isFdpSys ? 'FSDP' : 'PP';
      const q1Num = isFdpSys ? (s.fsdp_q1_inv_A ?? s.principal_peak_q1_inv_A) : (s.principal_peak_q1_inv_A ?? s.fsdp_q1_inv_A);
      const q1 = (q1Num !== null && q1Num !== undefined) ? `${peakLbl} Q₁=${Number(q1Num).toFixed(2)} Å⁻¹` : '';
      const r1 = s.r1_bond_length_A ? `r₁=${Number(s.r1_bond_length_A).toFixed(2)} Å` : '';
      const th = s.mean_bond_angle_deg ? `θ=${Number(s.mean_bond_angle_deg).toFixed(1)}°` : '';
      const ring = s.dominant_ring_or_voronoi || '';
      const logRc = s.log10_rc ?? s.estimated_log10_rc_K_per_s;
      const gfaPills = [
        s.tg_K !== null && s.tg_K !== undefined ? `<span class="gfa-pill" title="Real Data: literature-reported glass transition temperature">T<sub>g</sub>=${Number(s.tg_K).toFixed(0)} K</span>` : '',
        s.tx_K !== null && s.tx_K !== undefined ? `<span class="gfa-pill" title="Real Data: literature-reported crystallization onset temperature">T<sub>x</sub>=${Number(s.tx_K).toFixed(0)} K</span>` : '',
        s.delta_tx_K !== null && s.delta_tx_K !== undefined ? `<span class="gfa-pill" title="Real Data: supercooled liquid region">&Delta;T<sub>x</sub>=${Number(s.delta_tx_K).toFixed(0)} K</span>` : '',
        logRc !== null && logRc !== undefined
          ? (s.rc_provenance === 'measured'
              ? `<span class="gfa-pill" style="background:#ECFDF5;border-color:#6EE7B7;color:#065F46;" title="Real Data: direct literature-measured critical cooling rate">log<sub>10</sub>R<sub>c</sub>=${Number(logRc).toFixed(1)} K/s [Real Data]</span>`
              : `<span class="gfa-pill" style="background:#FFFBEB;border-color:#FCD34D;color:#92400E;" title="Model Estimate: synthesis-regime critical cooling rate estimate">est. log<sub>10</sub>R<sub>c</sub>=${Number(logRc).toFixed(1)} K/s [Model Estimate]</span>`)
          : ''
      ].filter(Boolean).join('');
      const theoryDoiHtml = s.foundational_theory_doi
        ? `<div><a class="theory-doi-link" href="https://doi.org/${escapeHtml(s.foundational_theory_doi)}" target="_blank" rel="noopener noreferrer">Foundational Theory DOI: ${escapeHtml(s.foundational_theory_doi)}${s.foundational_theory_reference ? ' — ' + escapeHtml(s.foundational_theory_reference) : ''} &nearr;</a></div>`
        : '';
      const provObj = (s.structural_characterization && s.structural_characterization.provenance) || {};
      const isExpBench = provObj.overall_type === 'direct_experimental_benchmark';
      const provPill = isExpBench
        ? `<span class="dp-pill dp-real" title="Catalog entry, DOI, and scalar peak anchors are from peer-reviewed literature">&#9679; Real Data</span><span class="dp-pill dp-recon" title="Continuous S(Q)/g(r) curves are coordination-conserving Fourier reconstructions anchored to published peaks">&#9679; Reconstruction (Lit. Anchored)</span>`
        : `<span class="dp-pill dp-real" title="Catalog entry and DOI are from peer-reviewed literature">&#9679; Real Data</span><span class="dp-pill dp-recon" title="Composition-weighted analytical Fourier reconstruction from constituent atomic fractions">&#9679; Reconstruction (Comp.-Weighted)</span>`;
      const flagBadge = auditFlagReason
        ? `<span style="background:#FEF3C7;border:1px solid #F59E0B;color:#92400E;font-size:10px;font-weight:800;padding:2px 6px;border-radius:4px;" title="${escapeHtml(auditFlagReason)}">&#9888;&#65039; Curve Advisory</span>`
        : '';
      const sroBadges = (q1 || r1 || th || ring || gfaPills || flagBadge) ? `
        <div style="display:flex;flex-wrap:wrap;gap:5px;margin-top:6px;align-items:center;">
          ${provPill}
          ${flagBadge}
          ${q1 ? `<span style="background:#EFF6FF;border:1px solid #BFDBFE;color:#1D4ED8;font-size:10.5px;font-weight:800;padding:2px 6px;border-radius:4px;">${escapeHtml(q1)}</span>` : ''}
          ${r1 ? `<span style="background:#F0FDF4;border:1px solid #BBF7D0;color:#15803D;font-size:10.5px;font-weight:800;padding:2px 6px;border-radius:4px;">${escapeHtml(r1)}</span>` : ''}
          ${th ? `<span style="background:#FEF3C7;border:1px solid #FDE68A;color:#B45309;font-size:10.5px;font-weight:800;padding:2px 6px;border-radius:4px;">${escapeHtml(th)}</span>` : ''}
          ${ring ? `<span style="background:#F3E8FF;border:1px solid #E9D5FF;color:#6D28D9;font-size:10.5px;font-weight:800;padding:2px 6px;border-radius:4px;">${escapeHtml(ring)}</span>` : ''}
          ${gfaPills}
        </div>
      ` : '';
      return `
        <div class="sys-card">
          <div class="sys-card-top">
            <div class="sys-formula">
              <span>${escapeHtml(s.formula)}</span>
              ${rawNote}
              ${tetTag}
            </div>
            <span class="class-badge ${escapeHtml(clsKey)}">${escapeHtml(s.material_class)}</span>
          </div>
          <div class="sys-meta">
            <div><strong>${escapeHtml(el.symbol)} Atomic Fraction:</strong> ${(s.atomic_fraction * 100).toFixed(1)} at.% &bull; <strong>Role:</strong> ${escapeHtml(elRole)}</div>
            <div><strong>Synthesis Regime:</strong> ${escapeHtml(regLabel)}</div>
            <div><strong>Local Coordination:</strong> ${escapeHtml(coordEnv)}</div>
            <div><strong>Verification:</strong> ${escapeHtml(s.verification_method)}</div>
          </div>
          ${sroBadges}
          ${auditFlagHtml}
          ${convHtml}
          <div style="display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:6px;margin-top:6px;">
            <div>
              <a class="doi-link" style="margin-top:0;" href="${escapeHtml(doiUrl)}" target="_blank" rel="noopener noreferrer">
                Verified DOI: ${escapeHtml(s.reference_doi)} — ${escapeHtml(srcRef)} &nearr;
              </a>
              ${theoryDoiHtml}
            </div>
            <button onclick="inspectSystemStructure(${origIdx})" style="padding:3px 8px;font-size:10.5px;font-weight:800;color:#0F766E;background:#F0FDFA;border:1.5px solid #14B8A6;border-radius:5px;cursor:pointer;white-space:nowrap;">
              &#128200; S(Q) &amp; g(r) &rarr;
            </button>
          </div>
        </div>
      `;
    }).join('');
  };

  function buildLinePlotSvg(points, xMin, xMax, yMin, yMax, xLabel, yLabel, strokeColor, fillColor, vMarkers, hBaseline) {
    const W = 540, H = 210;
    const padL = 44, padR = 18, padT = 30, padB = 34;
    const plotW = W - padL - padR;
    const plotH = H - padT - padB;
    const tx = x => padL + ((x - xMin) / Math.max(1e-6, xMax - xMin)) * plotW;
    const ty = y => padT + plotH - ((y - yMin) / Math.max(1e-6, yMax - yMin)) * plotH;

    let gridHtml = '';
    const yTicks = 4;
    for (let i = 0; i <= yTicks; i++) {
      const yVal = yMin + (i / yTicks) * (yMax - yMin);
      const py = ty(yVal);
      gridHtml += `<line x1="${padL}" y1="${py.toFixed(1)}" x2="${W - padR}" y2="${py.toFixed(1)}" stroke="#E2E8F0" stroke-width="1"/>`;
      gridHtml += `<text x="${padL - 6}" y="${(py + 3.5).toFixed(1)}" text-anchor="end" font-size="9.5" font-weight="600" fill="#475569">${yVal.toFixed(1)}</text>`;
    }

    const xTicks = 5;
    for (let i = 0; i <= xTicks; i++) {
      const xVal = xMin + (i / xTicks) * (xMax - xMin);
      const px = tx(xVal);
      gridHtml += `<line x1="${px.toFixed(1)}" y1="${padT}" x2="${px.toFixed(1)}" y2="${padT + plotH}" stroke="#F1F5F9" stroke-width="1"/>`;
      gridHtml += `<text x="${px.toFixed(1)}" y="${padT + plotH + 13}" text-anchor="middle" font-size="9.5" font-weight="600" fill="#475569">${xVal.toFixed(xMax > 30 ? 0 : 1)}</text>`;
    }

    let baseHtml = '';
    if (yMin < 0 && yMax > 0) {
      const zy = ty(0.0);
      baseHtml += `<line x1="${padL}" y1="${zy.toFixed(1)}" x2="${W - padR}" y2="${zy.toFixed(1)}" stroke="#64748B" stroke-width="1.2"/>`;
    }
    if (hBaseline !== null && hBaseline !== undefined && hBaseline >= yMin && hBaseline <= yMax) {
      const by = ty(hBaseline);
      baseHtml += `<line x1="${padL}" y1="${by.toFixed(1)}" x2="${W - padR}" y2="${by.toFixed(1)}" stroke="#94A3B8" stroke-width="1.2" stroke-dasharray="4,3"/>`;
    }

    const zeroY = ty(Math.max(yMin, Math.min(yMax, 0.0)));
    let polyPts = points.map(p => `${tx(p[0]).toFixed(1)},${ty(p[1]).toFixed(1)}`).join(' ');
    let areaPts = `${tx(points[0][0]).toFixed(1)},${zeroY.toFixed(1)} ` + polyPts + ` ${tx(points[points.length - 1][0]).toFixed(1)},${zeroY.toFixed(1)}`;

    let markersHtml = '';
    const sortedMarkers = (vMarkers || [])
      .filter(m => m && Number.isFinite(Number(m.x)) && Number(m.x) >= xMin && Number(m.x) <= xMax)
      .map(m => ({ ...m, mx: tx(Number(m.x)) }))
      .sort((a, b) => a.mx - b.mx);
    let prevRight = -Infinity;
    let prevRow = 0;
    sortedMarkers.forEach(m => {
      const lbl = String(m.label || '');
      const pillW = Math.max(54, lbl.length * 5.3 + 10);
      const pillX = Math.max(padL + 2, Math.min(W - padR - pillW - 2, m.mx - pillW / 2));
      const row = (pillX < prevRight + 4 && prevRow === 0) ? 1 : 0;
      const pillY = row === 0 ? (padT + 2) : (padT + 17);
      prevRight = Math.max(prevRight, pillX + pillW);
      prevRow = row;
      const col = m.color || '#EF4444';
      markersHtml += `<line x1="${m.mx.toFixed(1)}" y1="${padT}" x2="${m.mx.toFixed(1)}" y2="${padT + plotH}" stroke="${col}" stroke-width="1.4" stroke-dasharray="3,2"/>`;
      markersHtml += `<rect x="${pillX.toFixed(1)}" y="${pillY}" width="${pillW.toFixed(1)}" height="13" rx="3" fill="#FFFFFF" stroke="${col}" stroke-width="1"/>`;
      markersHtml += `<text x="${(pillX + pillW / 2).toFixed(1)}" y="${pillY + 9.5}" text-anchor="middle" font-size="8.2" font-weight="800" fill="${col}">${escapeHtml(lbl)}</text>`;
    });

    return `
      <svg class="sro-svg" viewBox="0 0 ${W} ${H}" xmlns="http://www.w3.org/2000/svg">
        ${gridHtml}
        ${baseHtml}
        <polygon points="${areaPts}" fill="${fillColor}" opacity="0.22"/>
        <polyline points="${polyPts}" fill="none" stroke="${strokeColor}" stroke-width="2.2" stroke-linecap="round" stroke-linejoin="round"/>
        ${markersHtml}
        <line x1="${padL}" y1="${padT}" x2="${padL}" y2="${padT + plotH}" stroke="#475569" stroke-width="1.3"/>
        <line x1="${padL}" y1="${padT + plotH}" x2="${W - padR}" y2="${padT + plotH}" stroke="#475569" stroke-width="1.3"/>
        <text x="${padL + plotW / 2}" y="${H - 4}" text-anchor="middle" font-size="10.5" font-weight="800" fill="#1E293B">${xLabel}</text>
        <text x="12" y="${padT + plotH / 2}" text-anchor="middle" font-size="10.5" font-weight="800" fill="#1E293B" transform="rotate(-90 12 ${padT + plotH / 2})">${yLabel}</text>
      </svg>
    `;
  }

  window.renderElementStructureTab = function(el) {
    const sel = document.getElementById('structSysSelect');
    const sumWrap = document.getElementById('structElementSummary');
    const plotsWrap = document.getElementById('structPlotsContainer');
    if (!sel || !sumWrap || !plotsWrap) return;

    const allSys = (el.verified_systems || []).map((s, idx) => ({ s, origIdx: idx }));
    const filteredSys = allSys.filter(({ s }) => doesSystemMatchGlobalFilters(s));
    const sroSum = el.structural_characterization_summary || {};
    if (!allSys.length) {
      sel.innerHTML = `<option value="">No verified amorphous systems for ${escapeHtml(el.symbol)}</option>`;
      sumWrap.innerHTML = `<strong>${escapeHtml(el.name)} (${escapeHtml(el.symbol)})</strong> has 0 verified inorganic amorphous systems in the catalog.`;
      plotsWrap.innerHTML = `<div class="prose-card">Select an active amorphous element (full or half colored cell) to inspect its Diffraction Structure Factor <em>S(Q)</em>, Radial &amp; Partial Pair Distribution Functions <em>g(r)</em>, Bond-Angle Distribution <em>P(&theta;)</em>, and Ring / Voronoi Topology.</div>`;
      return;
    }

    const globalActive = hasGlobalSystemFilters();
    const filterNotice = (globalActive && filteredSys.length < allSys.length)
      ? `<div style="margin-top:5px;padding-top:5px;border-top:1px solid #E2E8F0;display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;color:#0369A1;">
           <span>Filtered by active toolbar filters: <strong>${filteredSys.length}</strong> of <strong>${allSys.length}</strong> systems shown.</span>
           <button class="export-btn" style="padding:2px 8px;font-size:10.5px;" onclick="clearGlobalFilters()">Clear global filters</button>
         </div>`
      : '';

    if (!filteredSys.length) {
      sel.innerHTML = `<option value="">0 systems match active global filters</option>`;
      sumWrap.innerHTML = `<div class="prose-card" style="padding:8px 11px;font-size:11.5px;background:#F8FAFC;">${filterNotice || `No systems for ${escapeHtml(el.symbol)} match the current toolbar filters.`}</div>`;
      plotsWrap.innerHTML = `<div class="prose-card">No verified systems for <strong>${escapeHtml(el.symbol)}</strong> match the active toolbar filters. Clear global filters to view all ${allSys.length} systems.</div>`;
      return;
    }

    sel.innerHTML = filteredSys.map(({ s, origIdx }) => {
      const rawTag = (s.raw_formula && s.raw_formula !== s.formula) ? ` (${s.raw_formula})` : '';
      const pType = (s.structural_characterization && s.structural_characterization.provenance && s.structural_characterization.provenance.overall_type) || '';
      const srcTag = pType === 'direct_experimental_benchmark' ? '🔬 Lit. Peak Anchors + Analytic Curves' : '⚖️ Comp.-Weighted Analytic';
      const flagPrefix = getCurveAuditFlag(s) ? '⚠️ ' : '';
      return `<option value="${origIdx}">${flagPrefix}${escapeHtml(s.formula)}${escapeHtml(rawTag)} — ${escapeHtml(s.material_class)} [${srcTag}] (${escapeHtml(s.reference_doi)})</option>`;
    }).join('');

    const q1Obj = sroSum.fsdp_q1_range_inv_A || sroSum.q1_range_inv_A;
    const q1Range = q1Obj ? `${q1Obj.min.toFixed(2)}–${q1Obj.max.toFixed(2)} Å⁻¹ (mean ${q1Obj.mean.toFixed(2)} Å⁻¹)` : '—';
    const r1Range = sroSum.r1_bond_length_range_A ? `${sroSum.r1_bond_length_range_A.min.toFixed(2)}–${sroSum.r1_bond_length_range_A.max.toFixed(2)} Å (mean ${sroSum.r1_bond_length_range_A.mean.toFixed(2)} Å)` : '—';
    const thRange = sroSum.mean_bond_angle_range_deg ? `${sroSum.mean_bond_angle_range_deg.min.toFixed(1)}°–${sroSum.mean_bond_angle_range_deg.max.toFixed(1)}° (mean ${sroSum.mean_bond_angle_range_deg.mean.toFixed(1)}°)` : '—';
    const expCnt = filteredSys.filter(({ s }) => (s.structural_characterization?.provenance?.overall_type === 'direct_experimental_benchmark')).length;
    const reconCnt = filteredSys.length - expCnt;

    sumWrap.innerHTML = `
      <div class="prose-card" style="padding:8px 11px;font-size:11.5px;background:#F8FAFC;">
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:6px;">
          <strong>${escapeHtml(el.name)} (${escapeHtml(el.symbol)}) Ensemble SRO/MRO Summary (${filteredSys.length} Systems):</strong>
          <span style="display:inline-flex;gap:6px;flex-wrap:wrap;">
            <span class="prov-badge prov-exp">&#128300; ${expCnt} Lit. Peak-Anchored Benchmarks</span>
            <span class="prov-badge prov-recon">&#9878;&#65039; ${reconCnt} Comp.-Weighted Analytic</span>
          </span>
        </div>
        <div style="margin-top:4px;">
          <strong>Diffraction <em>Q</em>₁ Range:</strong> ${escapeHtml(q1Range)} &nbsp;&bull;&nbsp;
          <strong>1st-Shell Bond <em>r</em>₁ Range:</strong> ${escapeHtml(r1Range)} &nbsp;&bull;&nbsp;
          <strong>Bond Angle <em>&theta;</em> Range:</strong> ${escapeHtml(thRange)}
        </div>
        ${filterNotice}
      </div>
    `;

    const keepExisting = filteredSys.some(x => x.origIdx === currentStructSysIdx);
    const nextIdx = keepExisting ? currentStructSysIdx : filteredSys[0].origIdx;
    sel.value = String(nextIdx);
    renderElementStructurePlots(nextIdx);
  };

  window.setStructureProbe = function(probe) {
    activeStructProbe = probe === 'neutron' ? 'neutron' : 'xray';
    const xBtn = document.getElementById('probeBtnXray');
    const nBtn = document.getElementById('probeBtnNeutron');
    if (xBtn) xBtn.classList.toggle('active', activeStructProbe === 'xray');
    if (nBtn) nBtn.classList.toggle('active', activeStructProbe === 'neutron');
    renderElementStructurePlots(currentStructSysIdx);
  };

  window.downloadStructureSVG = function() {
    const el = currentElement;
    const systems = (el && el.verified_systems) || [];
    const sys = systems[currentStructSysIdx];
    const svgs = document.querySelectorAll('#structPlotsContainer svg.sro-svg');
    if (!sys || svgs.length < 2) return;
    const probeLbl = activeStructProbe === 'neutron' ? 'Neutron b_coh' : 'X-Ray f(Q)';
    const sqInner = svgs[0].innerHTML;
    const grInner = svgs[1].innerHTML;
    const combined = `<?xml version="1.0" encoding="UTF-8"?>\n<svg xmlns="http://www.w3.org/2000/svg" width="560" height="470" viewBox="0 0 560 470" style="background:#FFFFFF;font-family:sans-serif;">\n  <text x="14" y="20" font-size="11.5" font-weight="bold" fill="#0F172A">${escapeHtml(sys.formula)} (${escapeHtml(sys.material_class)}) — Analytic Lorch-Fourier S(Q) &amp; g(r) (${escapeHtml(probeLbl)})</text>\n  <g transform="translate(10, 30)">${sqInner}</g>\n  <g transform="translate(10, 248)">${grInner}</g>\n</svg>`;
    triggerDownload(`${sys.formula}_${activeStructProbe}_SQ_gr.svg`, combined, 'image/svg+xml;charset=utf-8;');
  };

  window.renderElementStructurePlots = function(sysIdx) {
    const el = currentElement;
    const plotsWrap = document.getElementById('structPlotsContainer');
    if (!el || !plotsWrap) return;
    const systems = el.verified_systems || [];
    const idx = Number(sysIdx) || 0;
    currentStructSysIdx = idx;
    const sys = systems[idx];
    if (!sys || !sys.structural_characterization) {
      plotsWrap.innerHTML = `<div class="prose-card">No structural characterization profile available for this system.</div>`;
      return;
    }

    const sc = sys.structural_characterization;
    const prov = sc.provenance || {};
    const isExp = prov.overall_type === 'direct_experimental_benchmark';
    const sq = sc.diffraction_sq || {};
    const gr = sc.rdf_gr || {};
    const ba = sc.bond_angle_distribution || {};
    const rv = sc.ring_or_voronoi_distribution || {};
    const doiUrl = sys.doi_url || `https://doi.org/${sys.reference_doi}`;

    const isNeutron = activeStructProbe === 'neutron';
    const probeLabel = isNeutron ? 'Neutron b\u0304' : 'X-Ray f(Q)';
    const hasFsdp = sq.has_fsdp !== undefined ? sq.has_fsdp : (sys.material_class !== 'Metallic Glass');
    const peak1Title = sq.peak1_label || (hasFsdp ? 'First Sharp Diffraction Peak (FSDP)' : 'Principal Diffraction Peak (PP)');
    const peak1Short = hasFsdp ? 'FSDP' : 'PP';
    const q1Val = sq.fsdp_q1_inv_A ?? sq.principal_peak_q1_inv_A ?? sq.q1_inv_A ?? 1.5;

    const makeSourceBadge = (sec) => {
      const st = sec.source_type || prov.overall_type || 'composition_weighted_reconstruction';
      const isExpSec = st === 'direct_experimental_benchmark' || st === 'experimental_benchmark';
      const rawLbl = sec.source_badge || (isExpSec ? 'Experiment / Literature Benchmark' : 'Composition-Weighted Reconstruction');
      const cleanLbl = rawLbl.replace(/^(\uD83D\uDD2C|\u2696\uFE0F|\u2696)\s*/, '');
      if (isExpSec) {
        return `<span class="prov-badge prov-exp">&#128300; ${escapeHtml(cleanLbl)}</span>`;
      }
      return `<span class="prov-badge prov-recon">&#9878;&#65039; ${escapeHtml(cleanLbl)}</span>`;
    };

    // 1. S(Q) SVG (xMax = 10.8 A^-1 for full 42-point Fourier curve)
    const sqPts = (isNeutron ? sq.neutron_curve_points : sq.xray_curve_points) || sq.curve_points || [[0.6, 0.2], [2.0, 2.0], [10.8, 1.0]];
    const rawSqMin = Math.min(0.0, ...sqPts.map(p => p[1]));
    const sqYMin = rawSqMin < -0.015 ? rawSqMin * 1.15 : 0.0;
    const sqYMax = Math.max(2.6, ...sqPts.map(p => p[1])) * 1.08;
    const sqMarkers = [
      { x: q1Val, label: `${peak1Short} Q₁=${Number(q1Val).toFixed(2)}`, color: isNeutron ? '#7C3AED' : '#1D4ED8' }
    ];
    if (sq.principal_peak_q2_inv_A && Math.abs(sq.principal_peak_q2_inv_A - q1Val) > 0.35) {
      sqMarkers.push({ x: sq.principal_peak_q2_inv_A, label: `Q₂=${Number(sq.principal_peak_q2_inv_A).toFixed(2)}`, color: '#0F766E' });
    }
    const sqStroke = isNeutron ? '#7C3AED' : '#2563EB';
    const sqFill = isNeutron ? '#A78BFA' : '#60A5FA';
    const sqSvg = buildLinePlotSvg(sqPts, 0.4, 10.8, sqYMin, sqYMax, 'Scattering Vector Q (Å⁻¹)', `S(Q) [${probeLabel}]`, sqStroke, sqFill, sqMarkers, 1.0);

    // 2. g(r) SVG + Partial Pairs Table (null-matrix neutron uses differential G_N(r) = g_N(r) - 1 -> 0.0)
    const isNullMatrixNeutron = Boolean(isNeutron && gr.is_neutron_null_matrix);
    const grPts = (isNeutron ? gr.neutron_curve_points : gr.xray_curve_points) || gr.curve_points || [[1.0, 0.0], [2.0, 2.5], [7.0, 1.0]];
    const rawGrMin = Math.min(0.0, ...grPts.map(p => p[1]));
    const grYMin = rawGrMin < -0.015 ? rawGrMin * 1.15 : 0.0;
    const grYMax = Math.max(isNullMatrixNeutron ? 1.8 : 3.2, ...grPts.map(p => p[1])) * 1.08;
    const grMarkers = [
      { x: gr.r1_A, label: `r₁=${Number(gr.r1_A).toFixed(2)}Å`, color: '#15803D' },
      { x: gr.r2_A, label: `r₂=${Number(gr.r2_A).toFixed(2)}Å`, color: '#0369A1' }
    ];
    const grStroke = isNeutron ? '#0D9488' : '#16A34A';
    const grFill = isNeutron ? '#2DD4BF' : '#4ADE80';
    const grBaseline = isNullMatrixNeutron ? 0.0 : 1.0;
    const grYLabel = isNullMatrixNeutron ? 'G_N(r) [Neutron, null-matrix]' : `g(r) [${probeLabel}]`;
    const grSvg = buildLinePlotSvg(grPts, 0.8, 7.2, grYMin, grYMax, 'Interatomic Distance r (Å)', grYLabel, grStroke, grFill, grMarkers, grBaseline);

    const partials = gr.partial_pairs || [];
    const hasNegNeutron = partials.some(p => p.neutron_sign !== undefined && p.neutron_sign < 0);
    const negNeutronBanner = hasNegNeutron
      ? `<div style="margin-top:6px;padding:6px 9px;border-radius:6px;background:#FEF2F2;border:1px solid #FCA5A5;color:#991B1B;font-size:11px;"><strong>Negative Coherent Neutron Length (b<sub>coh</sub> &lt; 0):</strong> Constituents such as H, Li, Ti, Mn, or V carry negative bound coherent scattering lengths, producing inverted/null-contrast partial correlations in neutron total scattering!</div>`
      : '';
    const partialsHtml = partials.length ? `
      ${negNeutronBanner}
      <table class="partial-table">
        <thead>
          <tr>
            <th>Partial Pair &alpha;&ndash;&beta;</th>
            <th>1st-Shell <em>r<sub>&alpha;&beta;</sub></em> (Å)</th>
            <th style="${!isNeutron ? 'color:#1D4ED8;text-decoration:underline;' : ''}">X-Ray <em>w<sub>&alpha;&beta;</sub></em></th>
            <th style="${isNeutron ? 'color:#7C3AED;text-decoration:underline;' : ''}">Neutron <em>w<sub>&alpha;&beta;</sub></em></th>
            <th>Coord. <em>N<sub>&alpha;&beta;</sub></em></th>
            <th>Bonding &amp; Provenance</th>
          </tr>
        </thead>
        <tbody>
          ${partials.map(p => {
            const xw = p.xray_weight !== undefined ? `${(Number(p.xray_weight) * 100).toFixed(1)}%` : (p.composition_weight !== undefined ? `${(Number(p.composition_weight) * 100).toFixed(1)}%` : '—');
            const nwBase = p.neutron_weight !== undefined ? `${(Number(p.neutron_weight) * 100).toFixed(1)}%` : '—';
            const nwStr = (p.neutron_sign !== undefined && p.neutron_sign < 0)
              ? `<span style="color:#DC2626;font-weight:900;" title="Negative neutron scattering length product (phase-inverted contribution)">${nwBase} (b&lt;0)</span>`
              : nwBase;
            const pSrc = p.pair_source || '';
            const isLitPair = pSrc.includes('Experiment') || pSrc.includes('Literature');
            const pBadge = isLitPair
              ? `<span class="prov-badge prov-exp" style="font-size:9px;padding:1px 4px;">&#128300; ${escapeHtml(pSrc)}</span>`
              : `<span class="prov-badge prov-recon" style="font-size:9px;padding:1px 4px;">&#9878;&#65039; ${escapeHtml(pSrc || 'Radii Sum')}</span>`;
            return `
              <tr>
                <td><strong>${escapeHtml(p.pair)}</strong></td>
                <td>${Number(p.r_ij_A).toFixed(2)} Å</td>
                <td style="${!isNeutron ? 'font-weight:900;color:#1D4ED8;' : ''}">${xw}</td>
                <td style="${isNeutron ? 'font-weight:900;color:#7C3AED;' : ''}">${nwStr}</td>
                <td>${escapeHtml(p.coordination_number)}</td>
                <td><div style="font-size:10.5px;">${escapeHtml(p.bond_type)}</div><div style="margin-top:2px;">${pBadge}</div></td>
              </tr>
            `;
          }).join('')}
        </tbody>
      </table>
    ` : '';

    // 3. Bond-Angle Distribution P(theta) SVG
    const baPts = ba.curve_points || [[50, 0], [109.5, 1.0], [175, 0]];
    const baMarkers = [
      { x: ba.mean_angle_deg, label: `θ₁=${Number(ba.mean_angle_deg).toFixed(1)}°`, color: '#B45309' }
    ];
    if (ba.secondary_angle_deg) {
      baMarkers.push({ x: ba.secondary_angle_deg, label: `θ₂=${Number(ba.secondary_angle_deg).toFixed(0)}°`, color: '#7C3AED' });
    }
    const baSvg = buildLinePlotSvg(baPts, 45, 175, 0.0, 1.15, 'Intrapolyhedral / Interpolyhedral Angle θ (deg)', 'P(θ) (norm.)', '#D97706', '#FBBF24', baMarkers, null);

    // 4. Ring / Voronoi Bar Chart
    const bars = rv.bars || [];
    const maxPct = Math.max(40, ...bars.map(b => b.pct));
    const barsHtml = bars.map(b => {
      const wPct = Math.min(100, (b.pct / maxPct) * 100);
      const isDom = rv.dominant_motif && rv.dominant_motif.includes(b.label);
      const fillBg = isDom ? 'linear-gradient(90deg,#7C3AED,#6D28D9)' : 'linear-gradient(90deg,#38BDF8,#0284C7)';
      return `
        <div class="ring-bar-row">
          <div class="ring-bar-lbl">${escapeHtml(b.label)}</div>
          <div class="ring-bar-track">
            <div class="ring-bar-fill" style="width:${wPct.toFixed(1)}%;background:${fillBg};"></div>
          </div>
          <div class="ring-bar-val">${Number(b.pct).toFixed(1)}%</div>
        </div>
      `;
    }).join('');

    const rawOverallBadge = prov.overall_badge || (isExp ? 'Experiment / Literature Benchmark' : 'Composition-Weighted Reconstruction');
    const overallBadgeText = rawOverallBadge.replace(/^(\uD83D\uDD2C|\u2696\uFE0F|\u2696)\s*/, '');
    const benchRefText = prov.benchmark_reference || '';
    const compNoteText = prov.composition_weighting_note || '';
    const tab3FlagReason = getCurveAuditFlag(sys);
    const tab3FlagBanner = tab3FlagReason
      ? `<div style="margin-top:8px;padding:7px 10px;border-radius:6px;background:#FFFBEB;border:1.5px solid #F59E0B;color:#92400E;font-size:11.5px;"><strong>&#9888;&#65039; Curve Audit Advisory Flag:</strong> ${escapeHtml(tab3FlagReason)}</div>`
      : '';

    plotsWrap.innerHTML = `
      <div class="sro-plot-card" style="background:#F8FAFC;border-left:4px solid #0284C7;">
        <div style="display:flex;justify-content:space-between;align-items:flex-start;gap:8px;flex-wrap:wrap;">
          <div>
            <div style="font-size:14px;font-weight:800;color:#0F172A;display:flex;align-items:center;gap:7px;flex-wrap:wrap;">
              <span>${escapeHtml(sys.formula)}</span>
              <span style="font-size:12px;font-weight:600;color:#475569;">(${escapeHtml(sys.material_class)})</span>
              <span class="prov-badge ${isExp ? 'prov-exp' : 'prov-recon'}">${isExp ? '&#128300;' : '&#9878;&#65039;'} ${escapeHtml(overallBadgeText)}</span>
            </div>
            <div style="font-size:11.5px;color:#334155;margin-top:3px;"><strong>Local Coordination:</strong> ${escapeHtml(sys.coordination_environment || sys.local_coordination)}</div>
          </div>
          <a class="doi-link" style="margin-top:0;" href="${escapeHtml(doiUrl)}" target="_blank" rel="noopener noreferrer">DOI: ${escapeHtml(sys.reference_doi)} &nearr;</a>
        </div>
        <div style="font-size:11px;color:#475569;margin-top:6px;">
          <strong>Verified Reference:</strong> ${escapeHtml(sys.source_reference || sys.reference_citation)}
        </div>
        <div class="prov-banner ${isExp ? 'exp' : 'recon'}" style="margin-top:8px;margin-bottom:0;">
          <div><strong>Data Provenance:</strong> ${escapeHtml(benchRefText)}</div>
          <div style="margin-top:2px;font-size:11px;opacity:0.92;"><strong>Stoichiometric Composition Weighting:</strong> ${escapeHtml(compNoteText)}</div>
        </div>
        ${tab3FlagBanner}
      </div>

      <div class="sro-plot-card">
        <h4>
          <span>1. Diffraction Structure Factor <em>S(Q)</em> &mdash; ${escapeHtml(peak1Title)}</span>
          <span style="display:inline-flex;gap:5px;align-items:center;flex-wrap:wrap;">
            <span class="dp-pill dp-recon" title="Coordination-conserving Fourier reconstruction anchored to published peak positions">&#9679; Reconstruction</span>
            ${makeSourceBadge(sq)}
            <span class="sro-badge">${escapeHtml(peak1Short)} Q₁ = ${Number(q1Val).toFixed(2)} Å⁻¹ &bull; L<sub>MRO</sub> = ${Number(sq.correlation_length_L_A).toFixed(1)} Å</span>
          </span>
        </h4>
        ${sqSvg}
        <div class="sro-caption">
          <div><strong>Active Probe:</strong> ${escapeHtml(probeLabel)} &bull; <strong>Experimental Method:</strong> ${escapeHtml(sq.probe || 'X-ray / Neutron Total Scattering')}</div>
          <div style="margin-top:2px;"><strong>Source &amp; Weighting:</strong> ${escapeHtml(sq.source_detail || '')}</div>
          <div style="margin-top:2px;"><strong>Interpretation:</strong> ${escapeHtml(sq.physical_interpretation || '')}</div>
        </div>
      </div>

      <div class="sro-plot-card">
        <h4>
          <span>${isNullMatrixNeutron ? `2. Differential Pair Correlation <em>G<sub>N</sub>(r) = g<sub>N</sub>(r) &minus; 1</em> (${escapeHtml(probeLabel)}, Null-Matrix)` : `2. Radial Pair Distribution Function <em>g(r)</em> (${escapeHtml(probeLabel)})`}</span>
          <span style="display:inline-flex;gap:5px;align-items:center;flex-wrap:wrap;">
            <span class="dp-pill dp-recon" title="Coordination-conserving Fourier pair distribution reconstruction">&#9679; Reconstruction</span>
            ${makeSourceBadge(gr)}
            <span class="sro-badge">r₁ = ${Number(gr.r1_A).toFixed(2)} Å &bull; r₂/r₁ = ${Number(gr.r2_r1_ratio).toFixed(2)}</span>
          </span>
        </h4>
        ${grSvg}
        <div class="sro-caption">
          <div><strong>Source &amp; Weighting:</strong> ${escapeHtml(gr.source_detail || '')}</div>
          <div style="margin-top:2px;"><strong>Interpretation:</strong> ${escapeHtml(gr.physical_interpretation || '')}</div>
        </div>
      </div>

      <details class="sro-extra-details" id="sroExtraDetails">
        <summary>
          <span>Expand Bond Angles P(&theta;), Ring/Voronoi Topology &amp; Partial Pair Weights</span>
          <span style="color:#0284C7;">&#9662;</span>
        </summary>
        <div class="sro-extra-body">
          <div class="sro-plot-card">
            <h4>
              <span>Faber&ndash;Ziman Partial Pair Weights <em>w<sub>&alpha;&beta;</sub></em> &amp; Bond Lengths</span>
              <span style="display:inline-flex;gap:5px;align-items:center;flex-wrap:wrap;">
                ${partials.some(p => (p.pair_source || '').toLowerCase().includes('experimental') || (p.pair_source || '').toLowerCase().includes('benchmark')) ? '<span class="dp-pill dp-real">&#9679; Real Data (Benchmarks)</span>' : '<span class="dp-pill dp-recon">&#9679; Reconstruction</span>'}
                <span class="sro-badge">${partials.length} Partial Pairs</span>
              </span>
            </h4>
            ${partialsHtml || '<div class="sro-caption">No partial pair breakdown available.</div>'}
          </div>

          <div class="sro-plot-card">
            <h4>
              <span>3. Bond-Angle Distribution <em>P(&theta;)</em></span>
              <span style="display:inline-flex;gap:5px;align-items:center;flex-wrap:wrap;">
                <span class="dp-pill dp-recon" title="Gaussian-broadened bond-angle reconstruction anchored to literature coordination geometry">&#9679; Reconstruction</span>
                ${makeSourceBadge(ba)}
                <span class="sro-badge">&theta;&#772; = ${Number(ba.mean_angle_deg).toFixed(1)}° &plusmn; ${Number(ba.sigma_angle_deg).toFixed(1)}°</span>
              </span>
            </h4>
            ${baSvg}
            <div class="sro-caption">
              <div><strong>Source &amp; Weighting:</strong> ${escapeHtml(ba.source_detail || '')}</div>
              <div style="margin-top:2px;"><strong>Motif Geometry:</strong> ${escapeHtml(ba.motif_geometry || '')} &bull; ${escapeHtml(ba.physical_interpretation || '')}</div>
            </div>
          </div>

          <div class="sro-plot-card" style="margin-bottom:0;">
            <h4>
              <span>4. ${escapeHtml(rv.distribution_type || 'Ring Size / Voronoi Topology Distribution')}</span>
              <span style="display:inline-flex;gap:5px;align-items:center;flex-wrap:wrap;">
                ${(rv.source_badge || '').includes('Published RMC') ? '<span class="dp-pill dp-real">&#9679; Real Data (Literature RMC/AIMD)</span>' : '<span class="dp-pill dp-recon">&#9679; Reconstruction</span>'}
                ${makeSourceBadge(rv)}
                <span class="sro-badge">Dominant: ${escapeHtml(rv.dominant_motif || '')}</span>
              </span>
            </h4>
            <div style="margin-top:6px;">
              ${barsHtml}
            </div>
            <div class="sro-caption">
              <div><strong>Source &amp; Weighting:</strong> ${escapeHtml(rv.source_detail || '')}</div>
              <div style="margin-top:2px;"><strong>Topological Signature:</strong> ${escapeHtml(rv.physical_interpretation || '')}</div>
            </div>
          </div>
        </div>
      </details>
    `;
  };

  function renderElementCorrelations(el) {
    const chipsWrap = document.getElementById('drawerPartnerChips');
    const tableWrap = document.getElementById('drawerCorrTableWrap');

    const partners = el.top_cooccurring_partners || el.top_co_occurring_partners || [];
    if (partners.length === 0) {
      chipsWrap.innerHTML = `<span style="font-size:12px;color:#64748B;">No co-occurring partners in catalog.</span>`;
      tableWrap.innerHTML = `<div class="prose-card">This element has 0 recorded systems in <code>amorphous_materials.db</code>.</div>`;
      return;
    }

    chipsWrap.innerHTML = partners.map(p => {
      const pEl = ELEM_BY_SYM[p.partner.toLowerCase()];
      const bg = pEl ? pEl.color_hex : '#E2E8F0';
      const coCnt = p.cooccurrence_count ?? p.count ?? 0;
      const pSymEsc = escapeHtml(p.partner);
      return `
        <div class="partner-chip" onclick="openDrawer('${pSymEsc}')" role="button" tabindex="0" aria-label="Inspect partner element ${pSymEsc} (${coCnt} shared systems)" title="Click to inspect ${pSymEsc}">
          <span style="width:10px;height:10px;border-radius:50%;background:${bg};border:1px solid #475569;"></span>
          <span>${pSymEsc}</span>
          <span style="font-size:11px;color:#475569;">(${coCnt} sys)</span>
        </div>
      `;
    }).join('');

    const corrs = el.top_correlations || el.pair_correlations || [];
    const corrByPartner = {};
    corrs.forEach(c => { corrByPartner[c.partner] = c; });

    let rowsHtml = partners.map(p => {
      const c = corrByPartner[p.partner] || {};
      const coCnt = p.cooccurrence_count ?? p.count ?? c.co_occurrences ?? 0;
      const phiVal = c.pearson_phi ?? c.pearson_phi_binary;
      const rVal = c.stoichiometric_r ?? c.pearson_r_union_fraction;
      const nmiVal = c.normalized_mutual_info ?? c.normalized_mi;
      const phi = phiVal !== undefined ? phiVal.toFixed(3) : '—';
      const r = rVal !== undefined ? rVal.toFixed(3) : '—';
      const nmi = nmiVal !== undefined ? nmiVal.toFixed(3) : '—';

      const sharedSys = p.shared_systems || c.shared_systems || [];
      const sysPillsHtml = sharedSys.length
        ? `<div class="cooc-sys-list">` + sharedSys.map(s => {
            const safeFormula = String(s.formula).replace(/\\/g, '\\\\').replace(/'/g, "\\'");
            const tip = `${s.formula} (${s.material_class || ''}) — DOI: ${s.reference_doi || ''} — Click to view S(Q), g(r) & Rings`;
            return `<span class="cooc-sys-pill" role="button" tabindex="0" onclick="inspectSystemStructure('${escapeHtml(safeFormula)}')" title="${escapeHtml(tip)}">${escapeHtml(s.formula)}</span>`;
          }).join('') + `</div>`
        : '—';

      return `
        <tr>
          <td style="white-space:nowrap;"><strong role="button" tabindex="0" style="cursor:pointer;color:#0369A1;" onclick="openDrawer('${escapeHtml(p.partner)}')">${escapeHtml(el.symbol)}–${escapeHtml(p.partner)}</strong></td>
          <td style="text-align:center;"><strong>${coCnt}</strong></td>
          <td>${sysPillsHtml}</td>
          <td>${phi}</td>
          <td>${r}</td>
          <td>${nmi}</td>
        </tr>
      `;
    }).join('');

    tableWrap.innerHTML = `
      <table class="corr-table">
        <thead>
          <tr>
            <th>Pair</th>
            <th>Count</th>
            <th>All Shared Amorphous Systems (Click System for S(Q), g(r) &amp; Rings)</th>
            <th>&phi;<sub>ij</sub></th>
            <th>r<sub>ij</sub></th>
            <th>NMI</th>
          </tr>
        </thead>
        <tbody>${rowsHtml}</tbody>
      </table>
    `;
  }

  function renderElementMechanism(el) {
    const catTitleVal = el.category_title || el.amorphous_category_label || '';
    document.getElementById('drawerMechanism').innerHTML = `
      <p style="margin-bottom:8px;"><strong>Structural Role:</strong> ${escapeHtml(catTitleVal)} (<code>fill_mode = "${escapeHtml(el.fill_mode)}"</code>)</p>
      <p>${escapeHtml(el.mechanism_summary || '')}</p>
    `;

    const convWrap = document.getElementById('drawerConversions');
    const convs = el.conversion_examples || el.conversion_benchmarks || [];
    if (convs.length === 0) {
      convWrap.innerHTML = `<div class="prose-card" style="font-size:12px;color:#64748B;">See Verified Systems tab for full stoichiometric compositions and experimental verification references.</div>`;
    } else {
      convWrap.innerHTML = convs.map(c => {
        const parentSys = c.parent_crystalline_system || c.crystalline_parent || '';
        const inducedSys = c.amorphous_system_induced || c.amorphous_system || '';
        const promoter = c.promoting_element || c.added_element || '';
        const mech = c.structural_mechanism || c.mechanism || '';
        const refDoi = c.reference_doi || c.doi || '';
        return `
          <div class="prose-card" style="border-left:3.5px solid #0284C7;">
            <div style="font-weight:800;color:#0F172A;margin-bottom:4px;">
              ${escapeHtml(parentSys)} &rarr; <span style="color:#0369A1;">${escapeHtml(inducedSys)}</span>
              <span style="font-size:11px;color:#475569;">(Promoter: ${escapeHtml(promoter)})</span>
            </div>
            <div style="font-size:11.5px;color:#334155;margin-bottom:4px;">${escapeHtml(mech)}</div>
            <div style="font-size:11px;color:#64748B;">Verification: ${escapeHtml(c.verification)} &bull; DOI: ${escapeHtml(refDoi)}</div>
          </div>
        `;
      }).join('');
    }

    const ref = el.crystalline_reference || {};
    const cryst = el.crystallography || {};
    const elecCfgObj = el.electronic_configuration || {};
    const chemBondObj = el.chemical_bonding || {};
    const lat = ref.lattice_constants || cryst.lattice_parameters || {};
    const latStr = lat.a ? `a=${lat.a} Å${lat.c ? ', c=' + lat.c + ' Å' : ''}` : '—';
    const elecCfgStr = el.electron_configuration || elecCfgObj.abbreviated || elecCfgObj.full || '—';
    const chemSeriesStr = el.chemical_series || el.chemical_family || '';
    const paulingEN = el.electronegativity_pauling ?? chemBondObj.electronegativity_pauling ?? '—';
    const radiusPm = el.atomic_radius_pm ?? chemBondObj.atomic_radius_pm;
    const crystStruct = ref.crystal_structure || cryst.crystal_system || '—';
    const spaceGrp = ref.space_group || cryst.space_group_symbol || '';

    document.getElementById('drawerAtomicGrid').innerHTML = `
      <div class="metric-box">
        <div class="m-lbl">Electron Config</div>
        <div class="m-val" style="font-size:13px;">${escapeHtml(elecCfgStr)}</div>
        <div class="m-sub">${escapeHtml(chemSeriesStr)}</div>
      </div>
      <div class="metric-box">
        <div class="m-lbl">Pauling Electronegativity</div>
        <div class="m-val">${escapeHtml(paulingEN)}</div>
        <div class="m-sub">Radius: ${radiusPm ? escapeHtml(radiusPm) + ' pm' : '—'}</div>
      </div>
      <div class="metric-box">
        <div class="m-lbl">Reference Crystal</div>
        <div class="m-val" style="font-size:13px;">${escapeHtml(crystStruct)}</div>
        <div class="m-sub">${escapeHtml(spaceGrp)} (${escapeHtml(latStr)})</div>
      </div>
    `;
  }

  // =========================================================================
  // INTERACTIVE THREE.JS 3D COORDINATION MOTIF VIEWER
  // =========================================================================
  let threeState = {
    renderer: null,
    scene: null,
    camera: null,
    controls: null,
    motifGroup: null,
    animId: null,
    paused: false,
    autoRotate: true,
    showPolyCage: true,
    cageMeshes: [],
    containerId: 'canvasHolder'
  };

  function clearThreeScene() {
    if (threeState.animId) {
      cancelAnimationFrame(threeState.animId);
      threeState.animId = null;
    }
    if (threeState.controls && typeof threeState.controls.dispose === 'function') {
      threeState.controls.dispose();
    }
    if (threeState.scene) {
      threeState.scene.traverse(obj => {
        if (obj.geometry && typeof obj.geometry.dispose === 'function') {
          obj.geometry.dispose();
        }
        if (obj.material) {
          const mats = Array.isArray(obj.material) ? obj.material : [obj.material];
          mats.forEach(m => {
            if (m && typeof m.dispose === 'function') m.dispose();
          });
        }
      });
      if (typeof threeState.scene.clear === 'function') {
        threeState.scene.clear();
      }
    }
    if (threeState.renderer) {
      if (typeof threeState.renderer.dispose === 'function') {
        threeState.renderer.dispose();
      }
      if (typeof threeState.renderer.forceContextLoss === 'function') {
        try { threeState.renderer.forceContextLoss(); } catch (_) {}
      }
      if (threeState.renderer.domElement) {
        threeState.renderer.domElement.remove();
      }
    }
    threeState.renderer = null;
    threeState.scene = null;
    threeState.camera = null;
    threeState.controls = null;
    threeState.motifGroup = null;
    threeState.cageMeshes = [];
  }

  function pauseThreeAnimation() {
    threeState.paused = true;
    if (threeState.animId) {
      cancelAnimationFrame(threeState.animId);
      threeState.animId = null;
    }
  }

  function resumeThreeAnimation() {
    threeState.paused = false;
    if (!threeState.animId && threeState.renderer && threeState.scene && threeState.camera && !document.hidden) {
      const drawer = document.getElementById('inspectionDrawer');
      const modal = document.getElementById('modal3D');
      const tabOverview = document.getElementById('pane-overview');
      const isDrawer3dVisible = drawer && drawer.classList.contains('open') && tabOverview && tabOverview.classList.contains('active');
      const isModalOpen = modal && modal.classList.contains('open');
      if (isDrawer3dVisible || isModalOpen) {
        function animateFrame() {
          if (threeState.paused || document.hidden || !threeState.renderer || !threeState.scene || !threeState.camera) {
            threeState.animId = null;
            return;
          }
          threeState.animId = requestAnimationFrame(animateFrame);
          if (threeState.autoRotate && threeState.motifGroup) {
            threeState.motifGroup.rotation.y += 0.0065;
          }
          if (threeState.controls) threeState.controls.update();
          threeState.renderer.render(threeState.scene, threeState.camera);
        }
        threeState.animId = requestAnimationFrame(animateFrame);
      }
    }
  }

  function createSphere(radius, colorHex, pos) {
    const geom = new THREE.SphereGeometry(radius, 28, 28);
    const mat = new THREE.MeshPhysicalMaterial({
      color: colorHex,
      roughness: 0.25,
      metalness: 0.15,
      clearcoat: 0.3
    });
    const mesh = new THREE.Mesh(geom, mat);
    mesh.position.set(pos[0], pos[1], pos[2]);
    return mesh;
  }

  function createBond(p1, p2, radius, colorHex) {
    const v1 = new THREE.Vector3(...p1);
    const v2 = new THREE.Vector3(...p2);
    const dir = new THREE.Vector3().subVectors(v2, v1);
    const len = dir.length();
    const geom = new THREE.CylinderGeometry(radius, radius, len, 16);
    const mat = new THREE.MeshStandardMaterial({ color: colorHex, roughness: 0.4, metalness: 0.2 });
    const cyl = new THREE.Mesh(geom, mat);
    const mid = new THREE.Vector3().addVectors(v1, v2).multiplyScalar(0.5);
    cyl.position.copy(mid);
    cyl.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), dir.clone().normalize());
    return cyl;
  }

  function addTetrahedronCage(group, center, vertices, colorHex) {
    const geom = new THREE.BufferGeometry();
    const v = vertices;
    const indices = [
      0, 1, 2,
      0, 2, 3,
      0, 3, 1,
      1, 3, 2
    ];
    const positions = [];
    v.forEach(pt => positions.push(pt[0], pt[1], pt[2]));
    geom.setAttribute('position', new THREE.Float32BufferAttribute(positions, 3));
    geom.setIndex(indices);
    geom.computeVertexNormals();

    const mat = new THREE.MeshPhysicalMaterial({
      color: colorHex,
      transparent: true,
      opacity: 0.24,
      side: THREE.DoubleSide,
      roughness: 0.2
    });
    const mesh = new THREE.Mesh(geom, mat);
    mesh.visible = threeState.showPolyCage;
    group.add(mesh);
    threeState.cageMeshes.push(mesh);

    // Wireframe edges
    const edges = [[0,1],[0,2],[0,3],[1,2],[2,3],[3,1]];
    edges.forEach(([i, j]) => {
      const edgeLine = createBond(v[i], v[j], 0.025, 0x94A3B8);
      edgeLine.visible = threeState.showPolyCage;
      group.add(edgeLine);
      threeState.cageMeshes.push(edgeLine);
    });
  }

  function buildMotifGeometry(group, el) {
    const motifId = (el.motif_3d && el.motif_3d.motif_id) || 'corner_sharing_tetrahedra';
    const primaryColor = el.color_hex || '#38BDF8';
    const anionColor = '#10B981';
    const modColor = '#F472B6';

    if (motifId === 'corner_sharing_tetrahedra' || motifId === 'conditional_tetrahedron' || motifId === 'hydrogen_passivated_tetrahedron') {
      // Two corner-sharing MX4 tetrahedra bridged at [0, 0, 0]
      const c1 = [-1.25, 0.0, 0.0];
      const v1 = [
        [0.0, 0.0, 0.0],
        [-1.75, 1.12, 0.0],
        [-1.75, -0.56, 0.97],
        [-1.75, -0.56, -0.97]
      ];
      group.add(createSphere(0.36, primaryColor, c1));
      v1.forEach((pt, idx) => {
        const col = (motifId === 'hydrogen_passivated_tetrahedron' && idx === 1) ? '#F8FAFC' : anionColor;
        const rad = (motifId === 'hydrogen_passivated_tetrahedron' && idx === 1) ? 0.20 : 0.25;
        group.add(createSphere(rad, col, pt));
        group.add(createBond(c1, pt, 0.07, 0xE2E8F0));
      });
      addTetrahedronCage(group, c1, v1, primaryColor);

      // Second corner-sharing tetrahedron
      const c2 = [1.22, 0.22, 0.0];
      const v2 = [
        [0.0, 0.0, 0.0],
        [1.82, 1.24, 0.15],
        [1.68, -0.42, 1.02],
        [1.68, -0.42, -0.98]
      ];
      group.add(createSphere(0.36, primaryColor, c2));
      v2.slice(1).forEach(pt => {
        group.add(createSphere(0.25, anionColor, pt));
        group.add(createBond(c2, pt, 0.07, 0xE2E8F0));
      });
      group.add(createBond(c2, v2[0], 0.07, 0xE2E8F0));
      addTetrahedronCage(group, c2, v2, primaryColor);

      if (motifId === 'conditional_tetrahedron') {
        // Charge-compensating modifier cation near bridging oxygen
        const modPos = [0.0, -1.35, 0.65];
        group.add(createSphere(0.38, modColor, modPos));
        group.add(createBond(modPos, [0.0, 0.0, 0.0], 0.04, 0xF472B6));
      }
    } else if (motifId === 'mixed_trigonal_tetrahedral') {
      // Left: Planar BX3 triangle; Right: Corner-sharing BX4 tetrahedron
      const c1 = [-1.3, 0.0, 0.0];
      const tri = [
        [0.0, 0.0, 0.0],
        [-1.95, 1.1, 0.0],
        [-1.95, -1.1, 0.0]
      ];
      group.add(createSphere(0.34, primaryColor, c1));
      tri.forEach(pt => {
        group.add(createSphere(0.24, anionColor, pt));
        group.add(createBond(c1, pt, 0.07, 0xE2E8F0));
      });
      const c2 = [1.25, 0.0, 0.0];
      const tet = [
        [0.0, 0.0, 0.0],
        [1.75, 1.1, 0.0],
        [1.75, -0.55, 0.95],
        [1.75, -0.55, -0.95]
      ];
      group.add(createSphere(0.36, primaryColor, c2));
      tet.slice(1).forEach(pt => {
        group.add(createSphere(0.24, anionColor, pt));
        group.add(createBond(c2, pt, 0.07, 0xE2E8F0));
      });
      group.add(createBond(c2, tet[0], 0.07, 0xE2E8F0));
      addTetrahedronCage(group, c2, tet, primaryColor);
    } else if (motifId === 'trigonal_bridging_anion') {
      // Planar sp2-like trigonal bridging anion (e.g., N in a-Si3N4) with 3 radiating tetrahedral cations
      const center = [0.0, 0.0, 0.0];
      group.add(createSphere(0.36, primaryColor, center));
      const r = 1.42;
      for (let k = 0; k < 3; k++) {
        const a = -Math.PI / 2 + k * (2 * Math.PI / 3);
        const ux = Math.cos(a), uy = Math.sin(a);
        const tx = -uy, ty = ux;
        const mPos = [r * ux, r * uy, 0.0];
        group.add(createSphere(0.34, '#38BDF8', mPos));
        group.add(createBond(center, mPos, 0.08, 0xE2E8F0));
        // Radiating outer N ligands with zero inward foldback
        for (let j = 0; j < 3; j++) {
          const b = j * (2 * Math.PI / 3);
          const ep = [
            mPos[0] + 0.52 * ux + 0.88 * Math.cos(b) * tx,
            mPos[1] + 0.52 * uy + 0.88 * Math.cos(b) * ty,
            0.88 * Math.sin(b)
          ];
          group.add(createSphere(0.22, primaryColor, ep));
          group.add(createBond(mPos, ep, 0.055, 0x94A3B8));
        }
      }
    } else if (motifId === 'bridging_anion_dimer') {
      if (el && el.symbol === 'I') {
        // Large polarizable I- ion with 3 disordered mobile cation neighbors (no peripheral cages)
        const center = [0.0, 0.0, 0.0];
        group.add(createSphere(0.52, primaryColor, center));
        const neighbors = [[-1.45, -0.35, 0.55], [1.40, -0.45, -0.45], [0.10, 1.45, -0.35]];
        neighbors.forEach(p => {
          group.add(createSphere(0.34, '#38BDF8', p));
          group.add(createBond(center, p, 0.065, 0xCBD5E1));
        });
      } else {
        // Central bridging anion X at origin + 2 tetrahedral cations around it
        const center = [0.0, 0.25, 0.0];
        group.add(createSphere(0.38, primaryColor, center));
        const mPositions = [[-1.35, -0.35, 0.0], [1.35, -0.35, 0.0]];
        mPositions.forEach((mPos, idx) => {
          group.add(createSphere(0.34, '#38BDF8', mPos));
          group.add(createBond(center, mPos, 0.08, 0xE2E8F0));
          const sign = idx === 0 ? -1 : 1;
          const extras = [
            [mPos[0] + sign * 0.65, mPos[1] + 0.95, 0.55],
            [mPos[0] + sign * 0.65, mPos[1] - 0.85, 0.65],
            [mPos[0] + sign * 0.65, mPos[1] + 0.05, -0.95]
          ];
          extras.forEach(ep => {
            group.add(createSphere(0.22, primaryColor, ep));
            group.add(createBond(mPos, ep, 0.055, 0x94A3B8));
          });
        });
      }
    } else if (motifId === 'octahedral_polyhedral_intermediate') {
      // Central cation + 6 octahedral ligands
      const c = [0.0, 0.0, 0.0];
      group.add(createSphere(0.42, primaryColor, c));
      const oct = [
        [1.45, 0, 0], [-1.45, 0, 0],
        [0, 1.45, 0], [0, -1.45, 0],
        [0, 0, 1.45], [0, 0, -1.45]
      ];
      oct.forEach(pt => {
        group.add(createSphere(0.25, anionColor, pt));
        group.add(createBond(c, pt, 0.07, 0xE2E8F0));
      });
      const edges = [
        [0,2],[0,3],[0,4],[0,5],[1,2],[1,3],[1,4],[1,5],[2,4],[4,3],[3,5],[5,2]
      ];
      edges.forEach(([i, j]) => {
        const b = createBond(oct[i], oct[j], 0.025, 0xF59E0B);
        b.visible = threeState.showPolyCage;
        group.add(b);
        threeState.cageMeshes.push(b);
      });
    } else if (motifId === 'icosahedral_cluster_cn12') {
      // 13-atom <0,0,12,0> icosahedral short-range order cluster
      const c = [0.0, 0.0, 0.0];
      group.add(createSphere(0.42, primaryColor, c));
      const phi = (1 + Math.sqrt(5)) / 2;
      const rawVerts = [
        [-1,  phi, 0], [ 1,  phi, 0], [-1, -phi, 0], [ 1, -phi, 0],
        [ 0, -1,  phi], [ 0,  1,  phi], [ 0, -1, -phi], [ 0,  1, -phi],
        [ phi, 0, -1], [ phi, 0,  1], [-phi, 0, -1], [-phi, 0,  1]
      ];
      const scale = 0.88;
      const verts = rawVerts.map(v => [v[0]*scale, v[1]*scale, v[2]*scale]);
      verts.forEach((pt, i) => {
        const col = i % 3 === 0 ? '#38BDF8' : '#FB923C';
        group.add(createSphere(0.28, col, pt));
        group.add(createBond(c, pt, 0.055, 0xE2E8F0));
      });
      // Outer icosahedral cage edges
      for (let i = 0; i < verts.length; i++) {
        for (let j = i + 1; j < verts.length; j++) {
          const dx = verts[i][0] - verts[j][0];
          const dy = verts[i][1] - verts[j][1];
          const dz = verts[i][2] - verts[j][2];
          const d = Math.sqrt(dx*dx + dy*dy + dz*dz);
          if (d < 1.85) {
            const edge = createBond(verts[i], verts[j], 0.025, 0xF97316);
            edge.visible = threeState.showPolyCage;
            group.add(edge);
            threeState.cageMeshes.push(edge);
          }
        }
      }
    } else if (motifId === 'bmg_large_atom_cage') {
      // 15-atom Frank-Kasper Z15 polytetrahedral metallic coordination shell (zero oxygen NBOs)
      const c = [0.0, 0.0, 0.0];
      group.add(createSphere(0.48, primaryColor, c));
      const z15Verts = [];
      // Polar caps (2)
      z15Verts.push([0.0, 1.48, 0.0], [0.0, -1.48, 0.0]);
      // Upper 5-ring (5)
      for (let k = 0; k < 5; k++) {
        const ang = (k * 2 * Math.PI) / 5;
        z15Verts.push([1.15 * Math.cos(ang), 0.72, 1.15 * Math.sin(ang)]);
      }
      // Lower 5-ring staggered (5)
      for (let k = 0; k < 5; k++) {
        const ang = ((k + 0.5) * 2 * Math.PI) / 5;
        z15Verts.push([1.15 * Math.cos(ang), -0.72, 1.15 * Math.sin(ang)]);
      }
      // Equatorial 3-fold Frank-Kasper disclination ring (3)
      for (let k = 0; k < 3; k++) {
        const ang = (k * 2 * Math.PI) / 3 + 0.35;
        z15Verts.push([1.52 * Math.cos(ang), 0.0, 1.52 * Math.sin(ang)]);
      }
      z15Verts.forEach((pt, idx) => {
        const col = idx % 3 === 0 ? '#94A3B8' : (idx % 2 === 0 ? '#F59E0B' : '#38BDF8');
        const rad = idx >= 12 ? 0.29 : 0.25;
        group.add(createSphere(rad, col, pt));
        group.add(createBond(c, pt, 0.045, 0xCBD5E1));
      });
      for (let i = 0; i < z15Verts.length; i++) {
        for (let j = i + 1; j < z15Verts.length; j++) {
          const d = Math.hypot(
            z15Verts[i][0] - z15Verts[j][0],
            z15Verts[i][1] - z15Verts[j][1],
            z15Verts[i][2] - z15Verts[j][2]
          );
          if (d < 1.58) {
            const edge = createBond(z15Verts[i], z15Verts[j], 0.022, 0xF97316);
            edge.visible = threeState.showPolyCage;
            group.add(edge);
            threeState.cageMeshes.push(edge);
          }
        }
      }
    } else if (motifId === 'modifier_nbo_cage') {
      // Large modifier cation coordinated by non-bridging oxygens attached to depolymerized SiO4 tetrahedra
      const modPos = [0.0, 0.0, 0.0];
      group.add(createSphere(0.46, primaryColor, modPos));
      const nboCoords = [
        [-1.15, 0.65, 0.35],
        [1.15, 0.65, -0.35],
        [0.0, -1.18, 0.55],
        [-0.85, -0.75, -0.85],
        [0.95, -0.55, 0.85],
        [0.0, 1.15, -0.75]
      ];
      nboCoords.forEach((pt, idx) => {
        group.add(createSphere(0.24, anionColor, pt));
        const ionicBond = createBond(modPos, pt, 0.038, 0xF472B6);
        group.add(ionicBond);
        if (idx < 2) {
          const siPos = [pt[0] * 1.65, pt[1] * 1.25, pt[2]];
          group.add(createSphere(0.32, '#38BDF8', siPos));
          group.add(createBond(pt, siPos, 0.07, 0xE2E8F0));
        }
      });
    } else {
      // Crystalline periodic reference cell tailored to the element's true ground-state crystal structure
      const kind = getCrystalStructureKind(el);
      const addCellEdge = (p1, p2, col = 0x64748B) => {
        const edge = createBond(p1, p2, 0.028, col);
        edge.visible = threeState.showPolyCage;
        group.add(edge);
        threeState.cageMeshes.push(edge);
      };
      const addBoxEdges = (pts) => {
        // pts indexed by (ix*4 + iy*2 + iz) for ix,iy,iz in {0,1}
        const pairs = [
          [0,1],[2,3],[4,5],[6,7],
          [0,2],[1,3],[4,6],[5,7],
          [0,4],[1,5],[2,6],[3,7]
        ];
        pairs.forEach(([i, j]) => addCellEdge(pts[i], pts[j]));
      };
      if (kind === 'simple_cubic') {
        const pts = [];
        for (let ix = -1; ix <= 1; ix += 2) {
          for (let iy = -1; iy <= 1; iy += 2) {
            for (let iz = -1; iz <= 1; iz += 2) {
              const p = [ix * 0.90, iy * 0.90, iz * 0.90];
              pts.push(p);
              group.add(createSphere(0.30, '#94A3B8', p));
            }
          }
        }
        addBoxEdges(pts);
      } else if (kind === 'fcc') {
        const pts = [];
        for (let ix = -1; ix <= 1; ix += 2) {
          for (let iy = -1; iy <= 1; iy += 2) {
            for (let iz = -1; iz <= 1; iz += 2) {
              const p = [ix * 0.95, iy * 0.95, iz * 0.95];
              pts.push(p);
              group.add(createSphere(0.25, '#94A3B8', p));
            }
          }
        }
        const faces = [
          [0.95, 0, 0], [-0.95, 0, 0],
          [0, 0.95, 0], [0, -0.95, 0],
          [0, 0, 0.95], [0, 0, -0.95]
        ];
        faces.forEach(fp => group.add(createSphere(0.28, '#38BDF8', fp)));
        addBoxEdges(pts);
      } else if (kind === 'hcp') {
        const R = 1.02;
        const hy = 0.82;
        const topRing = [];
        const botRing = [];
        for (let k = 0; k < 6; k++) {
          const ang = (k * Math.PI) / 3;
          const tp = [R * Math.cos(ang), hy, R * Math.sin(ang)];
          const bp = [R * Math.cos(ang), -hy, R * Math.sin(ang)];
          topRing.push(tp);
          botRing.push(bp);
          group.add(createSphere(0.24, '#94A3B8', tp));
          group.add(createSphere(0.24, '#94A3B8', bp));
        }
        group.add(createSphere(0.26, '#CBD5E1', [0, hy, 0]));
        group.add(createSphere(0.26, '#CBD5E1', [0, -hy, 0]));
        for (let k = 0; k < 3; k++) {
          const ang = (k * 2 * Math.PI) / 3 + Math.PI / 6;
          group.add(createSphere(0.28, '#10B981', [0.58 * Math.cos(ang), 0, 0.58 * Math.sin(ang)]));
        }
        for (let k = 0; k < 6; k++) {
          const nk = (k + 1) % 6;
          addCellEdge(topRing[k], topRing[nk]);
          addCellEdge(botRing[k], botRing[nk]);
          addCellEdge(topRing[k], botRing[k]);
        }
      } else if (kind === 'dhcp') {
        const R = 0.96;
        const ys = [-1.18, -0.39, 0.39, 1.18];
        const topRing = [];
        const botRing = [];
        for (let k = 0; k < 6; k++) {
          const ang = (k * Math.PI) / 3;
          const tp = [R * Math.cos(ang), ys[3], R * Math.sin(ang)];
          const bp = [R * Math.cos(ang), ys[0], R * Math.sin(ang)];
          topRing.push(tp);
          botRing.push(bp);
          group.add(createSphere(0.21, '#94A3B8', tp));
          group.add(createSphere(0.21, '#94A3B8', bp));
        }
        group.add(createSphere(0.23, '#CBD5E1', [0, ys[3], 0]));
        group.add(createSphere(0.23, '#CBD5E1', [0, ys[0], 0]));
        // B layer (y = -0.39) and C layer (y = +0.39)
        for (let k = 0; k < 3; k++) {
          const angB = (k * 2 * Math.PI) / 3 + Math.PI / 6;
          const angC = (k * 2 * Math.PI) / 3 + Math.PI / 2;
          group.add(createSphere(0.24, '#10B981', [0.56 * Math.cos(angB), ys[1], 0.56 * Math.sin(angB)]));
          group.add(createSphere(0.24, '#F59E0B', [0.56 * Math.cos(angC), ys[2], 0.56 * Math.sin(angC)]));
        }
        for (let k = 0; k < 6; k++) {
          const nk = (k + 1) % 6;
          addCellEdge(topRing[k], topRing[nk]);
          addCellEdge(botRing[k], botRing[nk]);
          addCellEdge(topRing[k], botRing[k]);
        }
      } else if (kind === 'bct') {
        const pts = [];
        for (let ix = -1; ix <= 1; ix += 2) {
          for (let iy = -1; iy <= 1; iy += 2) {
            for (let iz = -1; iz <= 1; iz += 2) {
              const p = [ix * 0.98, iy * 0.72, iz * 0.98];
              pts.push(p);
              group.add(createSphere(0.25, '#94A3B8', p));
            }
          }
        }
        const ctr = [0, 0, 0];
        group.add(createSphere(0.30, '#F59E0B', ctr));
        pts.forEach(p => group.add(createBond(ctr, p, 0.032, 0x94A3B8)));
        addBoxEdges(pts);
      } else if (kind === 'orthorhombic') {
        const pts = [];
        for (let ix = -1; ix <= 1; ix += 2) {
          for (let iy = -1; iy <= 1; iy += 2) {
            for (let iz = -1; iz <= 1; iz += 2) {
              const p = [ix * 1.18, iy * 0.86, iz * 0.64];
              pts.push(p);
              group.add(createSphere(0.23, '#94A3B8', p));
            }
          }
        }
        const b1 = [0.32, 0.18, -0.14];
        const b2 = [-0.32, -0.18, 0.14];
        group.add(createSphere(0.28, '#A855F7', b1));
        group.add(createSphere(0.28, '#A855F7', b2));
        group.add(createBond(b1, b2, 0.045, 0xCBD5E1));
        addBoxEdges(pts);
      } else if (kind === 'monoclinic') {
        const pts = [];
        const shear = 0.28;
        for (let ix = -1; ix <= 1; ix += 2) {
          for (let iy = -1; iy <= 1; iy += 2) {
            for (let iz = -1; iz <= 1; iz += 2) {
              const p = [ix * 0.96 + iy * shear, iy * 0.88, iz * 0.72];
              pts.push(p);
              group.add(createSphere(0.23, '#94A3B8', p));
            }
          }
        }
        const m1 = [-0.24, 0.20, 0.15];
        const m2 = [0.24, -0.20, -0.15];
        group.add(createSphere(0.28, '#EC4899', m1));
        group.add(createSphere(0.28, '#EC4899', m2));
        group.add(createBond(m1, m2, 0.045, 0xCBD5E1));
        addBoxEdges(pts);
      } else {
        // Default: BCC (body-centered cubic)
        const pts = [];
        for (let ix = -1; ix <= 1; ix += 2) {
          for (let iy = -1; iy <= 1; iy += 2) {
            for (let iz = -1; iz <= 1; iz += 2) {
              const p = [ix * 0.95, iy * 0.95, iz * 0.95];
              pts.push(p);
              group.add(createSphere(0.26, '#94A3B8', p));
            }
          }
        }
        const ctr = [0, 0, 0];
        group.add(createSphere(0.32, '#CBD5E1', ctr));
        pts.forEach(p => group.add(createBond(ctr, p, 0.032, 0x94A3B8)));
        addBoxEdges(pts);
      }
    }
  }

  function getCrystalStructureKind(el) {
    const raw = (
      (el && el.motif_3d && el.motif_3d.title) ||
      (el && el.atomic_properties && el.atomic_properties.crystal_structure) ||
      (el && el.crystal_structure) ||
      ''
    ).toLowerCase();
    if (raw.includes('simple cubic')) return 'simple_cubic';
    if (raw.includes('dhcp') || raw.includes('double hexagonal')) return 'dhcp';
    if (raw.includes('hcp') || raw.includes('hexagonal')) return 'hcp';
    if (raw.includes('bct') || raw.includes('tetragonal')) return 'bct';
    if (raw.includes('orthorhombic')) return 'orthorhombic';
    if (raw.includes('monoclinic')) return 'monoclinic';
    if (raw.includes('fcc') || raw.includes('face-centered') || raw.includes('face centered')) return 'fcc';
    if (raw.includes('bcc') || raw.includes('body-centered') || raw.includes('body centered')) return 'bcc';
    return 'bcc';
  }

  function render2DSvgMotifFallback(el, holder) {
    const m3d = el.motif_3d || {};
    const motifId = m3d.motif_id || (el.fill_mode === 'none' ? 'crystalline_reference' : 'corner_sharing_tetrahedra');
    const pCol = el.color_hex || '#38BDF8';
    const ligSym = m3d.ligand_symbol || 'O';
    const cnLbl = m3d.short_cn_label || 'CN';
    const angleLbl = m3d.bond_angle || 'Disordered local angles';
    const symEsc = escapeHtml(el.symbol);
    const ligEsc = escapeHtml(ligSym);
    let bodySvg = '';
    if (motifId === 'corner_sharing_tetrahedra' || motifId === 'conditional_tetrahedron' || motifId === 'hydrogen_passivated_tetrahedron') {
      bodySvg = `
        <polygon points="105,65 180,135 90,195 45,135" fill="${pCol}" fill-opacity="0.18" stroke="${pCol}" stroke-width="1.5" stroke-dasharray="4,3"/>
        <polygon points="275,75 350,145 270,200 180,135" fill="${pCol}" fill-opacity="0.18" stroke="${pCol}" stroke-width="1.5" stroke-dasharray="4,3"/>
        <line x1="110" y1="135" x2="180" y2="135" stroke="#E2E8F0" stroke-width="3"/>
        <line x1="110" y1="135" x2="105" y2="65" stroke="#E2E8F0" stroke-width="3"/>
        <line x1="110" y1="135" x2="90" y2="195" stroke="#E2E8F0" stroke-width="3"/>
        <line x1="110" y1="135" x2="45" y2="135" stroke="#E2E8F0" stroke-width="3"/>
        <line x1="270" y1="140" x2="180" y2="135" stroke="#E2E8F0" stroke-width="3"/>
        <line x1="270" y1="140" x2="275" y2="75" stroke="#E2E8F0" stroke-width="3"/>
        <line x1="270" y1="140" x2="350" y2="145" stroke="#E2E8F0" stroke-width="3"/>
        <line x1="270" y1="140" x2="270" y2="200" stroke="#E2E8F0" stroke-width="3"/>
        ${[ [105,65],[90,195],[45,135],[180,135],[275,75],[350,145],[270,200] ].map((pt, i) => `<circle cx="${pt[0]}" cy="${pt[1]}" r="11" fill="${(motifId==='hydrogen_passivated_tetrahedron'&&i===0)?'#F8FAFC':'#10B981'}" stroke="#0F172A" stroke-width="1.5"/><text x="${pt[0]}" y="${pt[1]+4}" text-anchor="middle" font-size="9" font-weight="bold" fill="#0F172A">${(motifId==='hydrogen_passivated_tetrahedron'&&i===0)?'H':ligEsc}</text>`).join('')}
        <circle cx="110" cy="135" r="18" fill="${pCol}" stroke="#FFFFFF" stroke-width="2"/><text x="110" y="140" text-anchor="middle" font-size="12" font-weight="bold" fill="#0F172A">${symEsc}</text>
        <circle cx="270" cy="140" r="18" fill="${pCol}" stroke="#FFFFFF" stroke-width="2"/><text x="270" y="145" text-anchor="middle" font-size="12" font-weight="bold" fill="#0F172A">${symEsc}</text>
      `;
    } else if (motifId === 'mixed_trigonal_tetrahedral') {
      const ligPts = [[70,75],[70,195],[195,135],[285,65],[355,135],[280,200]];
      bodySvg = `
        <polygon points="70,75 195,135 70,195" fill="${pCol}" fill-opacity="0.18" stroke="${pCol}" stroke-width="1.5" stroke-dasharray="4,3"/>
        <polygon points="285,65 355,135 280,200 195,135" fill="${pCol}" fill-opacity="0.18" stroke="${pCol}" stroke-width="1.5" stroke-dasharray="4,3"/>
        <line x1="115" y1="135" x2="195" y2="135" stroke="#E2E8F0" stroke-width="3"/>
        <line x1="115" y1="135" x2="70" y2="75" stroke="#E2E8F0" stroke-width="3"/>
        <line x1="115" y1="135" x2="70" y2="195" stroke="#E2E8F0" stroke-width="3"/>
        <line x1="275" y1="135" x2="195" y2="135" stroke="#E2E8F0" stroke-width="3"/>
        <line x1="275" y1="135" x2="285" y2="65" stroke="#E2E8F0" stroke-width="3"/>
        <line x1="275" y1="135" x2="355" y2="135" stroke="#E2E8F0" stroke-width="3"/>
        <line x1="275" y1="135" x2="280" y2="200" stroke="#E2E8F0" stroke-width="3"/>
        ${ligPts.map(pt => `<circle cx="${pt[0]}" cy="${pt[1]}" r="11" fill="#10B981" stroke="#0F172A" stroke-width="1.5"/><text x="${pt[0]}" y="${pt[1]+4}" text-anchor="middle" font-size="9" font-weight="bold" fill="#0F172A">${ligEsc}</text>`).join('')}
        <circle cx="115" cy="135" r="18" fill="${pCol}" stroke="#FFFFFF" stroke-width="2"/><text x="115" y="140" text-anchor="middle" font-size="12" font-weight="bold" fill="#0F172A">${symEsc}</text>
        <circle cx="275" cy="135" r="18" fill="${pCol}" stroke="#FFFFFF" stroke-width="2"/><text x="275" y="140" text-anchor="middle" font-size="12" font-weight="bold" fill="#0F172A">${symEsc}</text>
      `;
    } else if (motifId === 'bridging_anion_dimer') {
      const catEsc = escapeHtml(m3d.ligand_symbol || 'M');
      if (el && el.symbol === 'I') {
        const neighbors = [[105, 195], [295, 190], [200, 58]];
        bodySvg = `
          ${neighbors.map(p => `<line x1="200" y1="145" x2="${p[0]}" y2="${p[1]}" stroke="#CBD5E1" stroke-width="2.2" stroke-dasharray="5,4"/>`).join('')}
          ${neighbors.map(p => `<circle cx="${p[0]}" cy="${p[1]}" r="15" fill="#38BDF8" stroke="#0F172A" stroke-width="1.5"/><text x="${p[0]}" y="${p[1] + 4}" text-anchor="middle" font-size="10.5" font-weight="bold" fill="#0F172A">${catEsc}</text>`).join('')}
          <circle cx="200" cy="145" r="26" fill="${pCol}" stroke="#FFFFFF" stroke-width="2"/><text x="200" y="150" text-anchor="middle" font-size="13" font-weight="bold" fill="#0F172A">${symEsc}</text>
        `;
      } else {
        const periphLeft = [[60,125],[65,200],[115,215]];
        const periphRight = [[340,125],[335,200],[285,215]];
        bodySvg = `
          ${periphLeft.map(p => `<line x1="115" y1="165" x2="${p[0]}" y2="${p[1]}" stroke="#94A3B8" stroke-width="1.8" stroke-dasharray="4,3"/><circle cx="${p[0]}" cy="${p[1]}" r="5.5" fill="${pCol}" opacity="0.75"/>`).join('')}
          ${periphRight.map(p => `<line x1="285" y1="165" x2="${p[0]}" y2="${p[1]}" stroke="#94A3B8" stroke-width="1.8" stroke-dasharray="4,3"/><circle cx="${p[0]}" cy="${p[1]}" r="5.5" fill="${pCol}" opacity="0.75"/>`).join('')}
          <line x1="200" y1="120" x2="115" y2="165" stroke="#E2E8F0" stroke-width="3"/>
          <line x1="200" y1="120" x2="285" y2="165" stroke="#E2E8F0" stroke-width="3"/>
          <circle cx="115" cy="165" r="16" fill="#38BDF8" stroke="#0F172A" stroke-width="1.5"/><text x="115" y="169" text-anchor="middle" font-size="10.5" font-weight="bold" fill="#0F172A">${catEsc}</text>
          <circle cx="285" cy="165" r="16" fill="#38BDF8" stroke="#0F172A" stroke-width="1.5"/><text x="285" y="169" text-anchor="middle" font-size="10.5" font-weight="bold" fill="#0F172A">${catEsc}</text>
          <circle cx="200" cy="120" r="20" fill="${pCol}" stroke="#FFFFFF" stroke-width="2"/><text x="200" y="125" text-anchor="middle" font-size="12" font-weight="bold" fill="#0F172A">${symEsc}</text>
        `;
      }
    } else if (motifId === 'trigonal_bridging_anion') {
      const catEsc = escapeHtml(m3d.ligand_symbol || 'M');
      const cx = 200, cy = 135, r = 74;
      const cats = [0, 1, 2].map(k => {
        const a = -Math.PI / 2 + (k * 2 * Math.PI) / 3;
        return [cx + r * Math.cos(a), cy + r * Math.sin(a), a];
      });
      bodySvg = cats.map(([x, y, a]) => {
        const p1 = [x + 36 * Math.cos(a - 0.55), y + 36 * Math.sin(a - 0.55)];
        const p2 = [x + 36 * Math.cos(a + 0.55), y + 36 * Math.sin(a + 0.55)];
        return `
          <line x1="${x.toFixed(1)}" y1="${y.toFixed(1)}" x2="${p1[0].toFixed(1)}" y2="${p1[1].toFixed(1)}" stroke="#94A3B8" stroke-width="1.8" stroke-dasharray="4,3"/>
          <line x1="${x.toFixed(1)}" y1="${y.toFixed(1)}" x2="${p2[0].toFixed(1)}" y2="${p2[1].toFixed(1)}" stroke="#94A3B8" stroke-width="1.8" stroke-dasharray="4,3"/>
          <line x1="${cx}" y1="${cy}" x2="${x.toFixed(1)}" y2="${y.toFixed(1)}" stroke="#E2E8F0" stroke-width="3"/>
          <circle cx="${p1[0].toFixed(1)}" cy="${p1[1].toFixed(1)}" r="5" fill="${pCol}" opacity="0.75"/>
          <circle cx="${p2[0].toFixed(1)}" cy="${p2[1].toFixed(1)}" r="5" fill="${pCol}" opacity="0.75"/>
          <circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="15" fill="#38BDF8" stroke="#0F172A" stroke-width="1.5"/>
          <text x="${x.toFixed(1)}" y="${(y + 4).toFixed(1)}" text-anchor="middle" font-size="10" font-weight="bold" fill="#0F172A">${catEsc}</text>
        `;
      }).join('') + `<circle cx="200" cy="135" r="20" fill="${pCol}" stroke="#FFFFFF" stroke-width="2"/><text x="200" y="140" text-anchor="middle" font-size="12" font-weight="bold" fill="#0F172A">${symEsc}</text>`;
    } else if (motifId === 'bmg_large_atom_cage' || motifId === 'icosahedral_cluster_cn12') {
      const nShell = motifId === 'bmg_large_atom_cage' ? 15 : 12;
      const nodes = [];
      for (let i = 0; i < nShell; i++) {
        const a = (i * 2 * Math.PI) / nShell;
        const rx = i % 2 === 0 ? 84 : 68;
        const ry = i % 2 === 0 ? 68 : 82;
        nodes.push([200 + rx * Math.cos(a), 135 + ry * Math.sin(a)]);
      }
      const edgesSvg = nodes.map((p, i) => {
        const np = nodes[(i + 1) % nShell];
        return `<line x1="200" y1="135" x2="${p[0].toFixed(1)}" y2="${p[1].toFixed(1)}" stroke="#94A3B8" stroke-width="1.6"/><line x1="${p[0].toFixed(1)}" y1="${p[1].toFixed(1)}" x2="${np[0].toFixed(1)}" y2="${np[1].toFixed(1)}" stroke="#F97316" stroke-width="1.5" stroke-dasharray="3,2"/>`;
      }).join('');
      const spheresSvg = nodes.map((p, i) => `<circle cx="${p[0].toFixed(1)}" cy="${p[1].toFixed(1)}" r="10" fill="${i%2===0?'#F59E0B':'#94A3B8'}" stroke="#0F172A" stroke-width="1.2"/>`).join('');
      bodySvg = `${edgesSvg}${spheresSvg}<circle cx="200" cy="135" r="22" fill="${pCol}" stroke="#FFFFFF" stroke-width="2.2"/><text x="200" y="140" text-anchor="middle" font-size="13" font-weight="bold" fill="#0F172A">${symEsc}</text>`;
    } else if (motifId === 'modifier_nbo_cage') {
      const nbo = [[120,90],[280,90],[135,190],[265,190],[200,60],[200,205]];
      bodySvg = nbo.map((p, i) => `<line x1="200" y1="135" x2="${p[0]}" y2="${p[1]}" stroke="#F472B6" stroke-width="2" stroke-dasharray="4,2"/>${i<2?`<line x1="${p[0]}" y1="${p[1]}" x2="${i===0?65:335}" y2="90" stroke="#E2E8F0" stroke-width="2.5"/><circle cx="${i===0?65:335}" cy="90" r="14" fill="#38BDF8"/><text x="${i===0?65:335}" y="94" text-anchor="middle" font-size="10" font-weight="bold" fill="#0F172A">Si</text>`:''}<circle cx="${p[0]}" cy="${p[1]}" r="11" fill="#10B981"/><text x="${p[0]}" y="${p[1]+4}" text-anchor="middle" font-size="9" font-weight="bold" fill="#0F172A">O</text>`).join('') +
        `<circle cx="200" cy="135" r="20" fill="${pCol}" stroke="#FFFFFF" stroke-width="2"/><text x="200" y="140" text-anchor="middle" font-size="12" font-weight="bold" fill="#0F172A">${symEsc}</text>`;
    } else if (motifId === 'crystalline_reference' || el.fill_mode === 'none') {
      const kind = getCrystalStructureKind(el);
      if (kind === 'simple_cubic') {
        const cPts = [[135,75],[265,75],[265,195],[135,195]];
        bodySvg = `
          <rect x="135" y="75" width="130" height="120" fill="#94A3B8" fill-opacity="0.08" stroke="#64748B" stroke-width="2"/>
          ${cPts.map(p => `<circle cx="${p[0]}" cy="${p[1]}" r="13" fill="#94A3B8" stroke="#475569" stroke-width="1.8"/>`).join('')}
          <text x="200" y="140" text-anchor="middle" font-size="11" font-weight="bold" fill="#CBD5E1">${symEsc} (Simple Cubic)</text>
        `;
      } else if (kind === 'fcc') {
        const cPts = [[130,70],[270,70],[270,200],[130,200]];
        const fPts = [[200,70],[270,135],[200,200],[130,135],[200,135]];
        bodySvg = `
          <rect x="130" y="70" width="140" height="130" fill="#38BDF8" fill-opacity="0.08" stroke="#64748B" stroke-width="1.8"/>
          <line x1="130" y1="70" x2="270" y2="200" stroke="#475569" stroke-width="1.2" stroke-dasharray="4,3"/>
          <line x1="270" y1="70" x2="130" y2="200" stroke="#475569" stroke-width="1.2" stroke-dasharray="4,3"/>
          ${cPts.map(p => `<circle cx="${p[0]}" cy="${p[1]}" r="10" fill="#94A3B8" stroke="#475569" stroke-width="1.5"/>`).join('')}
          ${fPts.slice(0,4).map(p => `<circle cx="${p[0]}" cy="${p[1]}" r="10.5" fill="#38BDF8" stroke="#0F172A" stroke-width="1.4"/>`).join('')}
          <circle cx="200" cy="135" r="19" fill="#38BDF8" stroke="#FFFFFF" stroke-width="2"/><text x="200" y="140" text-anchor="middle" font-size="11.5" font-weight="bold" fill="#0F172A">${symEsc}</text>
        `;
      } else if (kind === 'hcp') {
        const hex = [0,1,2,3,4,5].map(k => {
          const a = (k * Math.PI) / 3;
          return [200 + 78 * Math.cos(a), 135 + 68 * Math.sin(a)];
        });
        const inner = [0,1,2].map(k => {
          const a = (k * 2 * Math.PI) / 3 + Math.PI / 6;
          return [200 + 38 * Math.cos(a), 135 + 34 * Math.sin(a)];
        });
        bodySvg = `
          <polygon points="${hex.map(p => `${p[0].toFixed(1)},${p[1].toFixed(1)}`).join(' ')}" fill="#10B981" fill-opacity="0.09" stroke="#64748B" stroke-width="1.8"/>
          ${hex.map(p => `<circle cx="${p[0].toFixed(1)}" cy="${p[1].toFixed(1)}" r="9.5" fill="#94A3B8" stroke="#475569" stroke-width="1.4"/>`).join('')}
          ${inner.map(p => `<circle cx="${p[0].toFixed(1)}" cy="${p[1].toFixed(1)}" r="10" fill="#10B981" stroke="#0F172A" stroke-width="1.4"/>`).join('')}
          <circle cx="200" cy="135" r="17" fill="#E2E8F0" stroke="#64748B" stroke-width="2"/><text x="200" y="140" text-anchor="middle" font-size="11" font-weight="bold" fill="#0F172A">${symEsc}</text>
        `;
      } else if (kind === 'dhcp') {
        const layers = [
          { y: 62, col: '#94A3B8', lbl: 'A' },
          { y: 110, col: '#10B981', lbl: 'B' },
          { y: 158, col: '#F59E0B', lbl: 'A/C' },
          { y: 206, col: '#94A3B8', lbl: 'A' }
        ];
        bodySvg = `
          <rect x="130" y="62" width="140" height="144" fill="#F59E0B" fill-opacity="0.07" stroke="#64748B" stroke-width="1.6" stroke-dasharray="4,3"/>
          ${layers.map((L, idx) => `
            <line x1="130" y1="${L.y}" x2="270" y2="${L.y}" stroke="${L.col}" stroke-width="1.5" stroke-dasharray="3,2"/>
            ${[145, 200, 255].map(x => `<circle cx="${x + (idx % 2 ? 12 : 0)}" cy="${L.y}" r="9" fill="${L.col}" stroke="#0F172A" stroke-width="1.3"/>`).join('')}
            <text x="288" y="${L.y + 4}" font-size="9.5" font-weight="bold" fill="#CBD5E1">${L.lbl}</text>
          `).join('')}
          <text x="108" y="138" text-anchor="end" font-size="11" font-weight="bold" fill="#E2E8F0">${symEsc}</text>
        `;
      } else if (kind === 'bct') {
        const cPts = [[120,86],[280,86],[280,184],[120,184]];
        bodySvg = `
          <rect x="120" y="86" width="160" height="98" fill="#F59E0B" fill-opacity="0.09" stroke="#64748B" stroke-width="2"/>
          ${cPts.map(p => `<line x1="200" y1="135" x2="${p[0]}" y2="${p[1]}" stroke="#94A3B8" stroke-width="1.6" stroke-dasharray="4,3"/><circle cx="${p[0]}" cy="${p[1]}" r="10" fill="#94A3B8" stroke="#475569" stroke-width="1.5"/>`).join('')}
          <circle cx="200" cy="135" r="19" fill="#F59E0B" stroke="#FFFFFF" stroke-width="2"/><text x="200" y="140" text-anchor="middle" font-size="11.5" font-weight="bold" fill="#0F172A">${symEsc}</text>
        `;
      } else if (kind === 'orthorhombic') {
        const cPts = [[108,82],[292,82],[292,188],[108,188]];
        bodySvg = `
          <rect x="108" y="82" width="184" height="106" fill="#A855F7" fill-opacity="0.09" stroke="#64748B" stroke-width="2"/>
          ${cPts.map(p => `<circle cx="${p[0]}" cy="${p[1]}" r="9.5" fill="#94A3B8" stroke="#475569" stroke-width="1.5"/>`).join('')}
          <line x1="170" y1="122" x2="230" y2="148" stroke="#CBD5E1" stroke-width="2.5"/>
          <circle cx="170" cy="122" r="15" fill="#A855F7" stroke="#FFFFFF" stroke-width="1.8"/><text x="170" y="126" text-anchor="middle" font-size="10.5" font-weight="bold" fill="#FFFFFF">${symEsc}</text>
          <circle cx="230" cy="148" r="15" fill="#A855F7" stroke="#FFFFFF" stroke-width="1.8"/><text x="230" y="152" text-anchor="middle" font-size="10.5" font-weight="bold" fill="#FFFFFF">${symEsc}</text>
        `;
      } else if (kind === 'monoclinic') {
        const poly = '148,74 282,74 252,196 118,196';
        const cPts = [[148,74],[282,74],[252,196],[118,196]];
        bodySvg = `
          <polygon points="${poly}" fill="#EC4899" fill-opacity="0.10" stroke="#64748B" stroke-width="2"/>
          ${cPts.map(p => `<circle cx="${p[0]}" cy="${p[1]}" r="9.5" fill="#94A3B8" stroke="#475569" stroke-width="1.5"/>`).join('')}
          <line x1="176" y1="120" x2="224" y2="152" stroke="#CBD5E1" stroke-width="2.5"/>
          <circle cx="176" cy="120" r="15" fill="#EC4899" stroke="#FFFFFF" stroke-width="1.8"/><text x="176" y="124" text-anchor="middle" font-size="10.5" font-weight="bold" fill="#FFFFFF">${symEsc}</text>
          <circle cx="224" cy="152" r="15" fill="#EC4899" stroke="#FFFFFF" stroke-width="1.8"/><text x="224" y="156" text-anchor="middle" font-size="10.5" font-weight="bold" fill="#FFFFFF">${symEsc}</text>
        `;
      } else {
        // BCC
        const cPts = [[130,70],[270,70],[270,200],[130,200]];
        bodySvg = `
          <rect x="130" y="70" width="140" height="130" fill="#94A3B8" fill-opacity="0.08" stroke="#64748B" stroke-width="2"/>
          ${cPts.map(p => `<line x1="200" y1="135" x2="${p[0]}" y2="${p[1]}" stroke="#94A3B8" stroke-width="1.6" stroke-dasharray="4,3"/><circle cx="${p[0]}" cy="${p[1]}" r="10" fill="#94A3B8" stroke="#475569" stroke-width="1.5"/>`).join('')}
          <circle cx="200" cy="135" r="20" fill="#E2E8F0" stroke="#64748B" stroke-width="2.2"/><text x="200" y="140" text-anchor="middle" font-size="12" font-weight="bold" fill="#0F172A">${symEsc}</text>
        `;
      }
    } else {
      const pts = [[200,55],[280,135],[200,215],[120,135],[248,88],[152,182]];
      bodySvg = `<polygon points="200,55 280,135 200,215 120,135" fill="${pCol}" fill-opacity="0.16" stroke="#F59E0B" stroke-width="1.5" stroke-dasharray="4,3"/>` +
        pts.map(p => `<line x1="200" y1="135" x2="${p[0]}" y2="${p[1]}" stroke="#CBD5E1" stroke-width="2.4"/><circle cx="${p[0]}" cy="${p[1]}" r="11" fill="#10B981" stroke="#0F172A" stroke-width="1.2"/><text x="${p[0]}" y="${p[1]+4}" text-anchor="middle" font-size="9" font-weight="bold" fill="#0F172A">${ligEsc}</text>`).join('') +
        `<circle cx="200" cy="135" r="20" fill="${pCol}" stroke="#FFFFFF" stroke-width="2"/><text x="200" y="140" text-anchor="middle" font-size="12" font-weight="bold" fill="#0F172A">${symEsc}</text>`;
    }
    holder.innerHTML = `
      <svg viewBox="0 0 400 250" width="100%" height="100%" xmlns="http://www.w3.org/2000/svg" style="display:block;">
        <rect width="400" height="250" fill="transparent"/>
        ${bodySvg}
        <rect x="10" y="10" width="96" height="22" rx="5" fill="#1E293B" stroke="#475569"/>
        <text x="58" y="25" text-anchor="middle" font-size="10.5" font-weight="bold" fill="#38BDF8">2D SVG (${escapeHtml(cnLbl)})</text>
        <text x="200" y="240" text-anchor="middle" font-size="10" font-weight="bold" fill="#CBD5E1">${escapeHtml(angleLbl)}</text>
      </svg>
    `;
  }

  function initOrUpdate3DScene(el, holderId) {
    const holder = document.getElementById(holderId);
    if (!holder) return;
    clearThreeScene();
    threeState.containerId = holderId;
    if (typeof THREE === 'undefined') {
      render2DSvgMotifFallback(el, holder);
      return;
    }

    const w = holder.clientWidth || 580;
    const h = holder.clientHeight || 270;

    try {
      const scene = new THREE.Scene();
      const camera = new THREE.PerspectiveCamera(42, w / h, 0.1, 100);
      camera.position.set(0, 1.4, 5.2);

      const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
      renderer.setSize(w, h);
      renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
      holder.innerHTML = '';
      holder.appendChild(renderer.domElement);

      const ambient = new THREE.AmbientLight(0xFFFFFF, 0.75);
      scene.add(ambient);
      const dirLight1 = new THREE.DirectionalLight(0xFFFFFF, 0.85);
      dirLight1.position.set(5, 8, 6);
      scene.add(dirLight1);
      const dirLight2 = new THREE.DirectionalLight(0x38BDF8, 0.35);
      dirLight2.position.set(-5, -4, -4);
      scene.add(dirLight2);

      const motifGroup = new THREE.Group();
      buildMotifGeometry(motifGroup, el);
      scene.add(motifGroup);

      let controls = null;
      if (THREE.OrbitControls) {
        controls = new THREE.OrbitControls(camera, renderer.domElement);
        controls.enableDamping = true;
        controls.dampingFactor = 0.06;
      }

      threeState.renderer = renderer;
      threeState.scene = scene;
      threeState.camera = camera;
      threeState.controls = controls;
      threeState.motifGroup = motifGroup;
      threeState.paused = false;

      renderer.render(scene, camera);
      resumeThreeAnimation();
    } catch (err) {
      clearThreeScene();
      render2DSvgMotifFallback(el, holder);
    }
  }

  window.toggleAutoRotate = function() {
    threeState.autoRotate = !threeState.autoRotate;
    const btn = document.getElementById('btnAutoRotate');
    if (btn) btn.classList.toggle('active', threeState.autoRotate);
  };

  window.togglePolyCage = function() {
    threeState.showPolyCage = !threeState.showPolyCage;
    const btn = document.getElementById('btnPolyCage');
    if (btn) btn.classList.toggle('active', threeState.showPolyCage);
    threeState.cageMeshes.forEach(m => { m.visible = threeState.showPolyCage; });
  };

  window.resetCamera = function() {
    if (threeState.camera) {
      threeState.camera.position.set(0, 1.4, 5.2);
      if (threeState.controls) threeState.controls.reset();
    }
    if (threeState.motifGroup) {
      threeState.motifGroup.rotation.set(0, 0, 0);
    }
  };

  window.openFullscreen3D = function() {
    if (!currentElement) return;
    const modal = document.getElementById('modal3D');
    modal.classList.add('open');
    const m3d = (currentElement && currentElement.motif_3d) || {};
    const mLabel = m3d.motif_label || m3d.title || '';
    const mCoord = m3d.typical_coordination || m3d.coordination_number || '';
    document.getElementById('modal3DTitle').textContent = `${currentElement.name} (${currentElement.symbol}) — ${mLabel}`;
    document.getElementById('modal3DSub').textContent = mCoord;
    setTimeout(() => initOrUpdate3DScene(currentElement, 'modal3DCanvas'), 40);
  };

  window.closeFullscreen3D = function() {
    const modal = document.getElementById('modal3D');
    if (modal) modal.classList.remove('open');
    const drawer = document.getElementById('inspectionDrawer');
    const tabOverview = document.getElementById('pane-overview');
    if (drawer && drawer.classList.contains('open') && tabOverview && tabOverview.classList.contains('active') && currentElement) {
      setTimeout(() => initOrUpdate3DScene(currentElement, 'canvasHolder'), 40);
    } else {
      clearThreeScene();
    }
  };

  document.addEventListener('visibilitychange', () => {
    if (document.hidden) {
      pauseThreeAnimation();
    } else {
      resumeThreeAnimation();
    }
  });

  document.addEventListener('keydown', e => {
    if (e.key === 'Escape') {
      const guideModal = document.getElementById('modalGuide');
      const modal = document.getElementById('modal3D');
      if (guideModal && guideModal.classList.contains('open')) {
        closeGuideModal();
      } else if (modal && modal.classList.contains('open')) {
        closeFullscreen3D();
      } else {
        closeDrawer();
      }
      return;
    }
    if (e.key === 'Enter' || e.key === ' ') {
      const target = e.target;
      const roleBtn = target && target.closest ? target.closest('[role="button"][tabindex="0"]') : null;
      if (roleBtn && target === roleBtn) {
        e.preventDefault();
        roleBtn.click();
      }
    }
  });

  // Dynamically synchronize toolbar class & synthesis regime counts with DATA.metadata
  const classSummaryRaw = (DATA.metadata && DATA.metadata.class_summary) || [];
  const classSummary = {};
  if (Array.isArray(classSummaryRaw)) {
    classSummaryRaw.forEach(item => {
      if (item && item.class) classSummary[item.class] = item.cnt ?? item.total_systems;
    });
  } else {
    Object.keys(classSummaryRaw).forEach(k => {
      classSummary[k] = classSummaryRaw[k]?.cnt ?? classSummaryRaw[k]?.total_systems ?? classSummaryRaw[k];
    });
  }
  const classLabels = {
    'Oxide': 'Oxides',
    'Chalcogenide': 'Chalcogenides',
    'Metallic Glass': 'Metallic Glasses',
    'Covalent Network': 'Covalent',
    'Halide': 'Halides'
  };
  Object.keys(classLabels).forEach(clsKey => {
    const btn = document.querySelector(`.filter-btn[data-filter="class:${clsKey}"]`);
    if (btn && classSummary[clsKey] !== undefined) {
      btn.textContent = `${classLabels[clsKey]} (${classSummary[clsKey]} sys)`;
    }
  });

  const regimeSummaryRaw = (DATA.metadata && DATA.metadata.synthesis_regime_summary) || [];
  const regimeSummary = {};
  if (Array.isArray(regimeSummaryRaw)) {
    regimeSummaryRaw.forEach(item => {
      if (item && item.synthesis_regime) regimeSummary[item.synthesis_regime] = item.cnt ?? item.total_systems;
    });
  } else {
    Object.keys(regimeSummaryRaw).forEach(k => {
      regimeSummary[k] = regimeSummaryRaw[k]?.cnt ?? regimeSummaryRaw[k]?.total_systems ?? regimeSummaryRaw[k];
    });
  }
  const regimeLabels = {
    'bulk_melt_quenched': 'Bulk Melt-Quenched',
    'rapid_quenched_ribbon': 'Rapid-Quenched Ribbon',
    'vapor_thin_film': 'Vapor / Thin-Film',
    'chemical_solid_state': 'Solid-State / Chemical'
  };
  Object.keys(regimeLabels).forEach(regKey => {
    const btn = document.querySelector(`.filter-btn[data-filter="regime:${regKey}"]`);
    if (btn && regimeSummary[regKey] !== undefined) {
      btn.textContent = `${regimeLabels[regKey]} (${regimeSummary[regKey]})`;
    }
  });

  // =========================================================================
  // VIEW 2: CRYSTAL VS. AMORPHOUS ADVANTAGES EXPLORER
  // =========================================================================
  window.setAdvantageDomain = function(domainId) {
    activeAdvDomain = domainId || 'all';
    renderAdvantagesView();
  };

  function renderAdvantagesView() {
    const advData = DATA.amorphous_advantage_benchmarks || {};
    const domains = advData.domains || [];
    const benchmarks = advData.benchmarks || [];
    const chipsWrap = document.getElementById('advDomainChips');
    const bannerWrap = document.getElementById('advDomainBanner');
    const gridWrap = document.getElementById('advCardsGrid');
    if (!chipsWrap || !gridWrap) return;

    const domainById = {};
    domains.forEach(d => { domainById[d.id] = d; });

    chipsWrap.innerHTML = [
      `<button class="adv-domain-chip ${activeAdvDomain === 'all' ? 'active' : ''}" onclick="setAdvantageDomain('all')">All Domains (${benchmarks.length})</button>`,
      ...domains.map(d => {
        const cnt = benchmarks.filter(b => b.domain_id === d.id).length;
        const isAct = activeAdvDomain === d.id;
        const safeId = escapeHtml(d.id);
        const styleAttr = isAct ? `style="background:#0F172A;border-color:#0F172A;color:#FFFFFF;box-shadow:inset 0 -3px 0 ${escapeHtml(d.accent_color)};"` : '';
        return `<button class="adv-domain-chip ${isAct ? 'active' : ''}" ${styleAttr} onclick="setAdvantageDomain('${safeId}')">${escapeHtml(d.short_label)} (${cnt})</button>`;
      })
    ].join('');

    if (bannerWrap) {
      if (activeAdvDomain !== 'all' && domainById[activeAdvDomain]) {
        const d = domainById[activeAdvDomain];
        bannerWrap.innerHTML = `
          <div class="adv-domain-banner" style="border-left-color:${escapeHtml(d.accent_color)};">
            <strong style="font-size:14px;color:#0F172A;">${escapeHtml(d.label)}</strong>
            <p style="margin-top:4px;">${escapeHtml(d.summary)}</p>
          </div>
        `;
      } else {
        bannerWrap.innerHTML = '';
      }
    }

    const filtered = activeAdvDomain === 'all'
      ? benchmarks
      : benchmarks.filter(b => b.domain_id === activeAdvDomain);

    gridWrap.innerHTML = filtered.map(b => {
      const d = domainById[b.domain_id] || { short_label: b.domain_label, accent_color: '#0284C7' };
      const aNum = Number(b.amorphous_numeric || 0);
      const cNum = Number(b.crystalline_numeric || 0);
      const lowerBetter = b.better_direction === 'lower';
      let aBar = 85, cBar = 25;
      if (b.scale_type === 'log10' && aNum > 0 && cNum > 0) {
        const la = lowerBetter ? -Math.log10(aNum) : Math.log10(aNum);
        const lc = lowerBetter ? -Math.log10(cNum) : Math.log10(cNum);
        const lMin = Math.min(la, lc) - 1.0;
        const lMax = Math.max(la, lc) + 0.5;
        aBar = Math.max(8, Math.min(100, ((la - lMin) / (lMax - lMin)) * 100));
        cBar = Math.max(8, Math.min(100, ((lc - lMin) / (lMax - lMin)) * 100));
      } else if (aNum > 0 || cNum > 0) {
        const effA = lowerBetter ? (aNum > 0 ? 1.0 / aNum : 0) : aNum;
        const effC = lowerBetter ? (cNum > 0 ? 1.0 / cNum : 0) : cNum;
        const maxV = Math.max(effA, effC, 1e-12);
        aBar = Math.max(8, (effA / maxV) * 100);
        cBar = Math.max(8, (effC / maxV) * 100);
      }

      const dirPill = lowerBetter ? 'Lower is better (inverse bar)' : 'Higher is better';
      const scalePill = b.scale_type === 'log10' ? 'Log10 FOM scale' : 'Linear scale';

      const elPills = (b.elements || []).map(sym => {
        const safeSym = escapeHtml(sym);
        return `<button class="adv-el-pill" onclick="switchMainView('ptable'); openDrawer('${safeSym}');" title="Inspect ${safeSym} in Periodic Table">${safeSym}</button>`;
      }).join('');
      const accent = escapeHtml(d.accent_color || '#0284C7');
      const safeDoi = encodeURIComponent(String(b.reference_doi || '')).replace(/%2F/g, '/');

      return `
        <article class="adv-card" style="border-top:3.5px solid ${accent};">
          <div>
            <div class="adv-card-head">
              <div>
                <span style="display:inline-block;font-size:10px;font-weight:800;text-transform:uppercase;color:#1E293B;background:${accent}18;border:1px solid ${accent}55;padding:2px 7px;border-radius:4px;letter-spacing:0.3px;">${escapeHtml(d.short_label)}</span>
                <h3 style="font-size:15.5px;font-weight:900;color:#0F172A;margin-top:4px;">${escapeHtml(b.chemical_formula)} &mdash; ${escapeHtml(b.metric_name)}</h3>
              </div>
              <span class="adv-factor-pill">${escapeHtml(b.advantage_factor_label)}</span>
            </div>

            <div class="adv-metric-compare" style="margin-top:10px;">
              <div class="adv-metric-side amorph">
                <div style="font-size:10px;font-weight:800;text-transform:uppercase;color:#0369A1;">Amorphous</div>
                <div style="font-size:14px;font-weight:900;color:#0F172A;margin-top:2px;">${escapeHtml(b.amorphous_value_display)}</div>
              </div>
              <div class="adv-metric-side">
                <div style="font-size:10px;font-weight:800;text-transform:uppercase;color:#475569;">Crystalline</div>
                <div style="font-size:14px;font-weight:900;color:#334155;margin-top:2px;">${escapeHtml(b.crystalline_value_display)}</div>
              </div>
            </div>

            <div class="adv-meta-pills">
              <span class="adv-meta-pill">${dirPill}</span>
              <span class="adv-meta-pill">${scalePill}</span>
            </div>

            <div class="adv-bar-wrap" style="margin-top:6px;">
              <div class="adv-bar-row">
                <span>Amorphous</span>
                <div class="adv-bar-track"><div class="adv-bar-fill" style="width:${aBar.toFixed(1)}%;background:${accent};"></div></div>
                <span class="adv-bar-val" title="${escapeHtml(b.amorphous_value_display)}">${escapeHtml(b.amorphous_value_display)}</span>
              </div>
              <div class="adv-bar-row">
                <span>Crystal</span>
                <div class="adv-bar-track"><div class="adv-bar-fill" style="width:${cBar.toFixed(1)}%;background:#94A3B8;"></div></div>
                <span class="adv-bar-val" title="${escapeHtml(b.crystalline_value_display)}">${escapeHtml(b.crystalline_value_display)}</span>
              </div>
            </div>

            <p style="font-size:12px;color:#334155;line-height:1.5;margin-top:10px;">
              <strong>Mechanism:</strong> ${escapeHtml(b.physical_mechanism)}
            </p>
            <p style="font-size:11px;color:#64748B;margin-top:5px;">
              <strong>Application:</strong> ${escapeHtml(b.application)}
            </p>
          </div>

          <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:6px;border-top:1px solid #E2E8F0;padding-top:8px;">
            <div style="display:flex;gap:5px;flex-wrap:wrap;align-items:center;">
              <span style="font-size:10.5px;font-weight:800;color:#64748B;">Elements:</span>
              ${elPills}
            </div>
            <a class="doi-link" style="margin-top:0;" href="https://doi.org/${safeDoi}" target="_blank" rel="noopener noreferrer">DOI: ${escapeHtml(b.reference_doi)} &nearr;</a>
          </div>
        </article>
      `;
    }).join('');
  }

  // =========================================================================
  // VIEW 3: FORMULA AMORPHIZABILITY CALCULATOR
  // =========================================================================
  const FALLBACK_RADII_PM = {
    H:32, He:37, Li:128, Be:96, B:84, C:76, N:71, O:66, F:64, Ne:58, Na:166, Mg:141, Al:121, Si:111, P:107, S:105, Cl:102, Ar:106,
    K:203, Ca:176, Sc:170, Ti:148, V:144, Cr:139, Mn:139, Fe:132, Co:126, Ni:124, Cu:128, Zn:122, Ga:122, Ge:120,
    As:119, Se:120, Br:120, Kr:116, Rb:220, Sr:195, Y:180, Zr:160, Nb:156, Mo:154, Tc:147, Ru:146, Rh:142, Pd:139, Ag:145, Cd:144,
    In:142, Sn:139, Sb:139, Te:138, I:139, Xe:140, Cs:244, Ba:215, La:187, Ce:182, Pr:182, Nd:181, Pm:181, Sm:180, Eu:199, Gd:179,
    Tb:176, Dy:175, Ho:174, Er:173, Tm:172, Yb:194, Lu:172, Hf:159, Ta:156, W:155, Re:151, Os:144, Ir:141, Pt:136,
    Au:144, Hg:149, Tl:148, Pb:147, Bi:148, Po:140, At:150, Rn:150, Fr:260, Ra:221, Ac:195, Th:179, Pa:169, U:175,
    Np:171, Pu:172, Am:166, Cm:166, Bk:168, Cf:168, Es:165, Fm:167, Md:173, No:176, Lr:161, Rf:157, Db:149, Sg:143,
    Bh:141, Hs:134, Mt:129, Ds:128, Rg:121, Cn:122, Nh:136, Fl:143, Mc:162, Lv:175, Ts:165, Og:157
  };

  function parseSimpleSegment(seg) {
    // Supports parentheses/brackets e.g. Ca(AlO2)2, [SiO4] and decimal stoichiometries e.g. Zr41.2Ti13.8
    const stack = [{ counts: {}, open: null }];
    const tokenRe = /([(\[])|([)\]])(\d+(?:\.\d+)?|\.\d+)?|([A-Z][a-z]?)(\d+(?:\.\d+)?|\.\d+)?/g;
    let m;
    let lastIdx = 0;
    while ((m = tokenRe.exec(seg)) !== null) {
      if (m.index !== lastIdx) {
        return { error: `Invalid syntax near "${seg.slice(lastIdx, lastIdx + 12)}" in formula.` };
      }
      lastIdx = tokenRe.lastIndex;
      if (m[1]) {
        stack.push({ counts: {}, open: m[1] });
      } else if (m[2]) {
        if (stack.length <= 1) {
          return { error: `Unmatched closing bracket "${m[2]}" in formula.` };
        }
        const expectedClose = stack[stack.length - 1].open === '(' ? ')' : ']';
        if (m[2] !== expectedClose) {
          return { error: `Mismatched brackets "${stack[stack.length - 1].open}...${m[2]}" in formula.` };
        }
        const top = stack.pop().counts;
        if (Object.keys(top).length === 0) {
          return { error: 'Empty group "()" or "[]" is not allowed in formula.' };
        }
        const mult = m[3] !== undefined ? Number(m[3]) : 1.0;
        if (!Number.isFinite(mult) || mult <= 0) {
          return { error: 'Stoichiometric multiplier must be strictly positive.' };
        }
        const cur = stack[stack.length - 1].counts;
        Object.keys(top).forEach(k => {
          cur[k] = (cur[k] || 0) + top[k] * mult;
        });
      } else if (m[4]) {
        const sym = m[4];
        const cnt = m[5] !== undefined ? Number(m[5]) : 1.0;
        if (!Number.isFinite(cnt) || cnt <= 0) {
          return { error: `Stoichiometric count for "${sym}" must be strictly positive.` };
        }
        if (!ELEM_BY_SYM[sym.toLowerCase()]) {
          return { error: `Unknown element symbol "${sym}" in formula.` };
        }
        const cur = stack[stack.length - 1].counts;
        cur[sym] = (cur[sym] || 0) + cnt;
      }
    }
    if (lastIdx !== seg.length) {
      return { error: `Invalid trailing characters "${seg.slice(lastIdx, lastIdx + 12)}" in formula.` };
    }
    if (stack.length !== 1) {
      return { error: `Unclosed bracket "${stack[stack.length - 1].open}" in formula.` };
    }
    if (Object.keys(stack[0].counts).length === 0) {
      return { error: `Could not parse formula segment "${seg}".` };
    }
    return { counts: stack[0].counts };
  }

  function parseChemicalFormula(rawInput) {
    const cleaned = String(rawInput || '')
      .trim()
      .replace(/[\u2010-\u2015\u2212]/g, '-')
      .replace(/[\u00B7\u2022\u22C5]/g, '·')
      .replace(/\s+/g, '');
    if (!cleaned) return { error: 'Please enter a chemical formula.' };
    if (/^[-·+]|[-·+]$|[-·+]{2,}/.test(cleaned)) {
      return { error: 'Invalid leading, trailing, or consecutive separator in formula.' };
    }
    const segments = cleaned.split(/[-·+]/);
    const total = {};
    for (const seg of segments) {
      if (!seg) return { error: 'Empty formula segment between separators.' };
      const leadMatch = seg.match(/^(\d+(?:\.\d+)?|\.\d+)([A-Z(\[].*)$/);
      const coeff = leadMatch ? Number(leadMatch[1]) : 1.0;
      if (!Number.isFinite(coeff) || coeff <= 0) {
        return { error: 'Leading stoichiometric coefficient must be strictly positive.' };
      }
      const body = leadMatch ? leadMatch[2] : seg;
      const parsed = parseSimpleSegment(body);
      if (parsed.error) return parsed;
      Object.keys(parsed.counts).forEach(sym => {
        total[sym] = (total[sym] || 0) + parsed.counts[sym] * coeff;
      });
    }
    const sum = Object.values(total).reduce((a, b) => a + b, 0);
    if (sum <= 0) return { error: 'Total stoichiometry must be positive.' };
    const fracs = {};
    Object.keys(total).forEach(sym => { fracs[sym] = total[sym] / sum; });
    return { counts: total, fracs };
  }

  window.loadCalcPreset = function(formula) {
    const inp = document.getElementById('calcFormulaInput');
    if (inp) inp.value = formula;
    runFormulaCalculator();
  };

  window.runFormulaCalculator = function() {
    const inp = document.getElementById('calcFormulaInput');
    const out = document.getElementById('calcResultsCard');
    if (!inp || !out) return;
    const rawFormula = inp.value.trim();
    const parsed = parseChemicalFormula(rawFormula);
    if (parsed.error) {
      out.innerHTML = '<div class="calc-status-banner poor"><strong>Parse Error:</strong> ' + escapeHtml(parsed.error) + '</div>';
      return;
    }

    const fracs = parsed.fracs;
    const syms = Object.keys(fracs);
    const NOBLE_GASES = new Set(['He','Ne','Ar','Kr','Xe','Rn','Og']);
    const SHORT_LIVED_RADIO_SET = new Set([
      'Tc','Pm','Po','At','Rn','Fr','Ra','Ac','Pa','Np','Pu','Am','Cm','Bk','Cf','Es','Fm','Md','No','Lr',
      'Rf','Db','Sg','Bh','Hs','Mt','Ds','Rg','Cn','Nh','Fl','Mc','Lv','Ts','Og'
    ]);
    const MOLECULAR_GAS_HALOGEN_SET = new Set(['H','N','O','F','Cl','Br','I']);
    const S_BLOCK_METALS = new Set(['Li','Na','K','Rb','Cs','Fr','Be','Mg','Ca','Sr','Ba','Ra']);
    const ANIONS = new Set(['O','S','Se','Te','F','Cl','Br','I','N']);
    const PBLOCK_NET = new Set(['Si','Ge','C','P','As','B','H']);
    const SINGLE_EL_PNICT_CHALC = new Set(['Se','S','Te','P','As','Sb']);
    const PNICTIDE_CATIONS = new Set(['Cd','Zn','Sn','In','Ga','Al','Si','Ge', ...((fracs.B || 0) <= 0.65 ? ['B'] : [])]);
    const PNICTIDE_ANIONS = new Set(['P','As','Sb']);
    const isSingleElPnictChalc = syms.length === 1 && SINGLE_EL_PNICT_CHALC.has(syms[0]);
    const isPureWater = syms.length === 2 && fracs.H && fracs.O && Math.abs(fracs.H / fracs.O - 2.0) < 0.20;
    const isPnictideNetwork = syms.every(s => PNICTIDE_CATIONS.has(s) || PNICTIDE_ANIONS.has(s))
      && syms.some(s => PNICTIDE_ANIONS.has(s))
      && syms.some(s => !PNICTIDE_ANIONS.has(s));
    const hasAnion = syms.some(s => ANIONS.has(s));
    const isPurePBlock = syms.every(s => PBLOCK_NET.has(s));
    const isNetworkRegime = hasAnion || isPurePBlock || isSingleElPnictChalc || isPureWater || isPnictideNetwork;
    const hasNobleGas = syms.some(s => NOBLE_GASES.has(s));
    const hasShortLivedRadio = syms.some(s => SHORT_LIVED_RADIO_SET.has(s));
    const isPureMolecularGasOrHalogen = !isPureWater && syms.every(s => MOLECULAR_GAS_HALOGEN_SET.has(s));

    let regimeHtml = '';
    if (hasNobleGas) {
      regimeHtml = `
        <div class="calc-status-banner poor">
          <div style="font-size:11px;font-weight:900;text-transform:uppercase;">Detected Regime: Closed-Shell Noble Gas</div>
          <div style="font-size:16px;font-weight:900;margin-top:2px;">Non-Glass-Forming Closed-Shell Noble Gas</div>
          <p style="font-size:12px;margin-top:4px;">Closed-shell van der Waals noble gases (He, Ne, Ar, Kr, Xe, Rn, Og) lack directional covalent or frustrated metallic bonding and freeze into FCC/HCP crystals without forming bulk glasses.</p>
        </div>
      `;
    } else if (hasShortLivedRadio) {
      regimeHtml = `
        <div class="calc-status-banner poor">
          <div style="font-size:11px;font-weight:900;text-transform:uppercase;">Detected Regime: Short-Lived Radioactive / Transuranic Element</div>
          <div style="font-size:16px;font-weight:900;margin-top:2px;">No Verified Bulk Amorphous Glass (Radioactive / Synthetic Element)</div>
          <p style="font-size:12px;margin-top:4px;">Contains a short-lived radioactive or synthetic transuranic element outside the verified bulk glass-forming catalog (primordial actinides Th and U are supported in heavy-metal fluoride/oxide glasses).</p>
        </div>
      `;
    } else if (isPureMolecularGasOrHalogen) {
      regimeHtml = `
        <div class="calc-status-banner poor">
          <div style="font-size:11px;font-weight:900;text-transform:uppercase;">Detected Regime: Molecular Gas / Halogen / Non-Network Species</div>
          <div style="font-size:16px;font-weight:900;margin-top:2px;">Non-Network Molecular Gas / Halogen (No Continuous Glass Framework)</div>
          <p style="font-size:12px;margin-top:4px;">Small diatomic/molecular species composed solely of H, N, O, or halogens (outside H-bonded vitreous a-H2O) form discrete van der Waals molecules rather than continuous 3D random networks.</p>
        </div>
      `;
    } else if (isNetworkRegime) {
      const HALIDES = new Set(['F','Cl','Br','I']);
      const isTetHalideFormer = s => (s === 'Be' && (fracs.F || 0) > 0) || (s === 'Zn' && !(fracs.F > 0) && ((fracs.Cl || 0) + (fracs.Br || 0) + (fracs.I || 0)) > 0);
      const TET_HALIDE_FORMERS = new Set(syms.filter(isTetHalideFormer));
      const ZR_TH_HALIDE_FORMERS = new Set(['Zr','Hf','Th','U']);
      const OCT_HALIDE_FORMERS = new Set([
        'Al','Ga','In','Sc','Y','Cd',
        ...(fracs.F > 0 ? ['Zn'] : []),
        'La','Ce','Pr','Nd','Sm','Eu','Gd','Tb','Dy','Ho','Er','Tm','Yb','Lu',
        'Pb','Bi','Sn','Ti'
      ]);
      const HEAVY_HALIDE_FORMERS = new Set([...ZR_TH_HALIDE_FORMERS, ...OCT_HALIDE_FORMERS]);
      const MULTIVALENT_HALIDE_FORMERS = new Set([...TET_HALIDE_FORMERS, ...HEAVY_HALIDE_FORMERS]);
      const hasOxChalcN = syms.some(s => s === 'O' || s === 'S' || s === 'Se' || s === 'Te' || s === 'N');
      const hasHalide = syms.some(s => HALIDES.has(s));
      const hasOxy = (fracs.O || 0) > 0;
      const isPureHalideNetwork = !hasOxChalcN && hasHalide && syms.some(s => MULTIVALENT_HALIDE_FORMERS.has(s));
      const isHeavyHalideGlass = isPureHalideNetwork && syms.some(s => HEAVY_HALIDE_FORMERS.has(s));
      const hasSoftBridge = syms.some(s => s === 'O' || s === 'S' || s === 'Se' || s === 'Te') || isPureHalideNetwork;

      const CANON_PRIMARY_CRN = new Set(['Si','Ge','B','P','As']);
      const hasCanonPrimary = syms.some(s => CANON_PRIMARY_CRN.has(s));
      const CONDITIONAL_INTERMEDIATES = new Set([
        'Al','Ga','In','Zn','Cd','Sn','Ti','Zr','Hf','V','Nb','Ta','Mo','W','Te','Sb','Bi','Pb','Hg','Sc','Th','Os',
        ...(!hasCanonPrimary ? ['Tl'] : [])
      ]);
      const hasConditionalIntermediate = syms.some(s => CONDITIONAL_INTERMEDIATES.has(s));
      const MODIFIERS_1 = new Set(['Li','Na','K','Rb','Cs','Ag', ...(hasOxy || hasHalide ? ['Cu'] : []), ...(hasCanonPrimary ? ['Tl'] : [])]);
      const MODIFIERS_2 = new Set(['Mg','Ca','Sr','Ba']);
      const MODIFIERS_3 = new Set(['Y','La','Ce','Pr','Nd','Sm','Eu','Gd','Tb','Dy','Ho','Er','Tm','Yb','Lu']);
      const MODIFIERS_4 = new Set(['U']);
      const MODIFIER_SET = new Set([...MODIFIERS_1, ...MODIFIERS_2, ...MODIFIERS_3, ...MODIFIERS_4]);

      let rMean = 0;
      let nc = 0;
      let modCharge = 0;
      let primaryFormerSum = 0;
      let formerSum = 0;
      let statusCls = 'optimal';
      let statusTitle = 'Boolchand / Phillips–Thorpe Isostatic Optimal Glass Window';
      let statusDesc = 'Mean coordination sits in the ideal stress-free / intermediate glass-forming window (2.35 ≤ <r> ≤ 2.60, n_c ≈ 3.0), maximizing glass-forming ability and suppressing crystallization enthalpy.';
      let box3Label = isHeavyHalideGlass ? 'Halide / Former X/M' : 'NBO / Tetrahedra';
      let nboValStr = '0.00';
      let nboSubStr = 'Fully polymerized';

      if (isSingleElPnictChalc) {
        const sym0 = syms[0];
        if (sym0 === 'Se') {
          rMean = 2.00; nc = 2.00;
          statusCls = 'optimal';
          statusTitle = 'Polymeric Chalcogen Chain / Ring Bulk Glass (Vitreous a-Se)';
          statusDesc = 'Archetypal melt-quenched polymeric chain/ring glass (T_g ≈ 304 K) stabilized by dihedral torsion barriers along entangled Se_n chains and Se_8 rings.';
          box3Label = 'Topology'; nboValStr = '2-CN Chain'; nboSubStr = 'Melt-quenched glass';
        } else if (sym0 === 'S') {
          rMean = 2.00; nc = 2.00;
          statusCls = 'moderate';
          statusTitle = 'Polymeric Sulfur Chain Glass (Rapid Quench Above λ-Transition)';
          statusDesc = 'Vitrifies by quenching polymeric liquid sulfur above the 159 °C λ-transition; relaxes toward crystalline S_8 rings near room temperature.';
          box3Label = 'Topology'; nboValStr = '2-CN Chain'; nboSubStr = 'Above λ-transition';
        } else if (sym0 === 'Te') {
          rMean = 2.00; nc = 2.00;
          statusCls = 'poor';
          statusTitle = 'Rapidly Crystallizing Metallic-Like Chalcogen Melt (Pure Te)';
          statusDesc = 'Strong inter-chain lone-pair / Peierls coupling causes rapid crystallization near room temperature; requires Ge/As/Ga cross-linking (e.g. Ge15Te85).';
          box3Label = 'Topology'; nboValStr = 'Peierls Chain'; nboSubStr = 'Needs cross-linker';
        } else if (sym0 === 'P' || sym0 === 'As') {
          rMean = 3.00; nc = 4.50;
          statusCls = 'moderate';
          statusTitle = 'Pyramidal 3-Coordinate Pnictogen Covalent Network';
          statusDesc = 'Overconstrained 3-fold pyramidal network (a-P / a-As) typically synthesized via chemical routes, high-pressure conversion, or vapor condensation.';
          box3Label = 'Topology'; nboValStr = '3-CN Pyramid'; nboSubStr = 'Vapor / chemical route';
        } else {
          rMean = 3.00; nc = 4.50;
          statusCls = 'poor';
          statusTitle = 'Peierls-Distorted Pnictogen Film (Crystallizes Without Confinement)';
          statusDesc = 'Pure amorphous Sb exhibits explosive Peierls crystallization unless ultrathin-confined (<10 nm) or stabilized by cryogenic vapor quenching.';
          box3Label = 'Topology'; nboValStr = 'Peierls Layer'; nboSubStr = 'Confinement required';
        }
      } else if (syms.length === 1 && syms[0] === 'B') {
        rMean = 5.50; nc = 10.75;
        statusCls = 'moderate';
        statusTitle = 'Overconstrained Icosahedral B₁₂ Covalent Network (a-B Film)';
        statusDesc = 'Elemental amorphous boron forms an overconstrained network of covalently cross-linked B₁₂ icosahedral cages, requiring CVD, sputtering, or electron-beam evaporation.';
        box3Label = 'Topology'; nboValStr = 'B₁₂ Cage'; nboSubStr = 'Vapor / CVD film';
      } else if (isPureWater) {
        rMean = 2.67; nc = 3.00;
        statusCls = 'moderate';
        statusTitle = 'Hyperquenched / Vapor-Deposited Tetrahedral H-Bonded Glass (a-H2O)';
        statusDesc = 'Hydrogen-bonded tetrahedral CRN (LDA / HDA) requiring hyperquenching (>10^6 K/s), cryogenic vapor deposition, or pressure-induced amorphization (T_g ≈ 136 K).';
        box3Label = 'H-Bond Lattice'; nboValStr = '4-CN (H-bond)'; nboSubStr = 'Hyperquench >10^6 K/s';
      } else if (isPnictideNetwork) {
        rMean = 4.00; nc = 7.00;
        const isGeChalcopyrite = syms.length >= 3 && (fracs.Ge || 0) > 0 && ((fracs.P || 0) + (fracs.As || 0)) > 0 && (fracs.Sb || 0) < 0.25;
        if (isGeChalcopyrite) {
          statusCls = 'optimal';
          statusTitle = 'Melt-Quenchable Tetrahedral II–IV–V₂ Chalcopyrite Glass';
          statusDesc = 'Cation chemical disorder and directional sp³ chalcopyrite bonding (e.g. CdGeAs2, CdGeP2) kinetically frustrate crystallization into a bulk tetrahedral semiconductor glass.';
        } else {
          statusCls = 'moderate';
          statusTitle = 'Overconstrained Tetrahedral III–V / Pnictide Semiconductor Film';
          statusDesc = 'Fully 4-fold tetrahedral sp³ network (<r> = 4.00, stressed-rigid) requiring flash evaporation, sputtering, or ion implantation to stabilize the amorphous state.';
        }
        box3Label = 'Bond Hybridization'; nboValStr = 'sp³ (CN=4)'; nboSubStr = 'Tetrahedral pnictide';
      } else {
        // Compute modifier charge & halide sublattice separation first
        syms.forEach(s => {
          const c = fracs[s];
          if (MODIFIERS_1.has(s)) modCharge += c * 1;
          else if (MODIFIERS_2.has(s)) modCharge += c * 2;
          else if (!isPureHalideNetwork && MODIFIERS_3.has(s)) modCharge += c * 3;
          else if (!isPureHalideNetwork && MODIFIERS_4.has(s)) modCharge += c * 4;
        });
        const halideAnionFrac = (!isPureHalideNetwork && hasOxChalcN)
          ? ((fracs.I || 0) + (fracs.Br || 0) + (fracs.Cl || 0))
          : 0;
        const halideSublatticeCharge = Math.min(modCharge, halideAnionFrac);
        const effectiveModCharge = Math.max(0, modCharge - halideSublatticeCharge);

        const getNetCoord = s => {
          if (isPureHalideNetwork && HALIDES.has(s)) return 2;
          if (isHeavyHalideGlass && ZR_TH_HALIDE_FORMERS.has(s)) return 7;
          if (isHeavyHalideGlass && OCT_HALIDE_FORMERS.has(s)) return 6;
          if (s === 'Al' || s === 'Ga') return (effectiveModCharge > 0 || (fracs.N || 0) > 0) ? 4 : 5;
          if (s === 'Te') return hasOxy ? 4 : 2;
          if (s === 'Sb') return hasOxy ? 5 : 3;
          const baseZ = {
            Si:4, Ge:4, C:4, Be:4, Zn:4, Cd:4, Pb:4,
            Zr:7, Hf:7, Th:8, U:7, Ta:6, Nb:6, Sc:6, Os:6, Sn:6, In:6,
            Ti:5, V:5, Mo:5, W:5, Bi:5,
            P:3, As:3, B:3, N:3, Hg:2,
            O:2, S:2, Se:2, F:1, Cl:1, Br:1, I:1, H:1,
            Li:1, Na:1, K:1, Rb:1, Cs:1, Ag:1, Cu:1, Tl:1,
            Mg:2, Ca:2, Sr:2, Ba:2
          };
          return baseZ[s] !== undefined ? baseZ[s] : 3;
        };

        const bridgeAnionSum = isPureHalideNetwork
          ? ((fracs.F || 0) + (fracs.Cl || 0) + (fracs.Br || 0) + (fracs.I || 0))
          : ((fracs.O || 0) + (fracs.S || 0) + (fracs.Se || 0) + (hasOxy ? 0 : (fracs.Te || 0)));

        let cationBondSum = 0;
        syms.forEach(s => {
          const isBridgeAnion = isPureHalideNetwork
            ? HALIDES.has(s)
            : (s === 'O' || s === 'S' || s === 'Se' || (!hasOxy && s === 'Te'));
          if (!isBridgeAnion && !MODIFIER_SET.has(s) && !HALIDES.has(s) && s !== 'N' && s !== 'H') {
            cationBondSum += fracs[s] * getNetCoord(s);
          }
        });
        const zBridgeEff = (!isPureHalideNetwork && bridgeAnionSum > 0 && cationBondSum > 2.0 * bridgeAnionSum)
          ? Math.max(2.0, cationBondSum / bridgeAnionSum)
          : 2.0;

        const seAsFormer = !hasOxy && (fracs.Se || 0) >= 0.40 && (hasCanonPrimary || !hasConditionalIntermediate || (fracs.Se || 0) >= 0.70);
        syms.forEach(s => {
          const c = fracs[s];
          const isBridgeAnion = !isPureHalideNetwork && (s === 'O' || s === 'S' || s === 'Se' || (!hasOxy && s === 'Te'));
          const z = isBridgeAnion ? zBridgeEff : getNetCoord(s);
          rMean += c * z;
          const isModifier = MODIFIER_SET.has(s);
          const bend = (!isModifier && z >= 2) ? (2 * z - 3) : 0;
          nc += c * (z / 2.0 + bend);

          const isPrimaryFormer = CANON_PRIMARY_CRN.has(s)
            || (s === 'C' && isPurePBlock)
            || (s === 'Se' && seAsFormer)
            || (isPureHalideNetwork && TET_HALIDE_FORMERS.has(s));
          if (isPrimaryFormer) primaryFormerSum += c;
          if (isPrimaryFormer || CONDITIONAL_INTERMEDIATES.has(s) || (isPureHalideNetwork && MULTIVALENT_HALIDE_FORMERS.has(s))) {
            formerSum += c;
          }
        });

        const chargeComp = !isPureHalideNetwork
          ? ((fracs.Al || 0) + (fracs.Ga || 0) + Math.min(fracs.B || 0, effectiveModCharge))
          : 0;
        const netNboCharge = Math.max(0, effectiveModCharge - chargeComp);
        const nboFrac = Math.min(netNboCharge, bridgeAnionSum);
        const nboDenom = primaryFormerSum > 0 ? primaryFormerSum : formerSum;
        const nboPerT = (!isHeavyHalideGlass && nboDenom > 0 && bridgeAnionSum > 0 && effectiveModCharge > 0)
          ? (nboFrac / nboDenom)
          : null;
        const halideToFormer = (isHeavyHalideGlass && formerSum > 0) ? (bridgeAnionSum / formerSum) : null;
        nc = Math.max(0.5, nc - nboFrac);

        const nonAnionCations = syms.filter(s =>
          !HALIDES.has(s)
          && s !== 'O' && s !== 'S' && s !== 'Se' && s !== 'N' && s !== 'H'
          && (hasOxy || s !== 'Te')
        );

        if (isHeavyHalideGlass) {
          if (halideToFormer > 7.5) {
            statusCls = 'poor';
            statusTitle = 'Modifier-Excess Ionic Halide Salt Melt';
            statusDesc = 'Excess alkali/alkaline-earth halide (X/M > 7.5) isolates MF₆–MF₈ polyhedra into an unpolymerized ionic salt melt that crystallizes rapidly.';
          } else if (nonAnionCations.length <= 1) {
            statusCls = 'poor';
            statusTitle = 'Non-Glass-Forming Single-Cation Halide (Rapid Crystallization)';
            statusDesc = 'Pure single-cation multivalent halides (e.g. LaF₃, ZrF₄, AlF₃, CdF₂, ZnF₂) lack modifier polyhedral frustration and crystallize rapidly upon cooling.';
          } else if (modCharge > 0 && (halideToFormer <= 5.8 || syms.length >= 5)) {
            statusCls = 'optimal';
            statusTitle = 'Heavy-Metal / Fluoroaluminate Polyhedral Halide Glass';
            statusDesc = 'Modifier cations frustrate crystallization and stabilize corner/edge-sharing MF₆–MF₈ halide polyhedral chains & rings (ZBLAN / ThF₄ / multicomponent fluoroaluminate glass regime).';
          } else {
            statusCls = 'moderate';
            statusTitle = 'Marginal / Unmodified Heavy-Metal Halide Network';
            statusDesc = 'Unmodified MF₃/MF₄ frameworks or low-component cryolite-like melts (e.g. pure AlF₃, ZrF₄, Na₃AlF₆) require multicomponent alkaline-earth/alkali halide modifiers or vapor quenching to suppress crystallization.';
          }
        } else if (formerSum === 0) {
          statusCls = 'poor';
          statusTitle = 'Highly Depolymerized Invert Melt / Non-Glass-Forming Modifier';
          statusDesc = 'Lacks a continuous polyhedral network former and crystallizes rapidly on cooling.';
        } else if (primaryFormerSum === 0 && !isPureHalideNetwork && !seAsFormer) {
          if (nonAnionCations.length <= 1) {
            statusCls = 'poor';
            statusTitle = 'Non-Glass-Forming Refractory / Conditional Compound (Rapid Crystallization on Melt Cooling)';
            statusDesc = 'Without a primary Zachariasen network former (Si, Ge, B, P, As) or multicomponent modifier frustration, edge/face-sharing high-CN polyhedra (or layered/Peierls chalcogenide sheets) crystallize rapidly upon melt cooling—requiring vapor deposition/ALD/sputtering, containerless levitation, or chemical synthesis (R_c,eff > 10^5–10^10 K/s).';
          } else if (halideSublatticeCharge === 0 && nboPerT !== null && nboPerT > 1.5) {
            statusCls = 'poor';
            statusTitle = 'Depolymerized / Perovskite Conditional Oxide (Rapid Crystallization)';
            statusDesc = 'High modifier-to-intermediate ratio (NBO/M > 1.5 without a primary CRN former, e.g. ABO₃ perovskite melts) favors rapid nucleation of dense crystalline phases.';
          } else {
            statusCls = 'moderate';
            statusTitle = 'Conditional Multicomponent Intermediate Glass / Amorphous Oxide-Chalcogenide';
            statusDesc = 'Lacks a canonical primary CRN former, but multicomponent cation mixing (e.g. tellurite, vanadate, aluminate, AOS thin-film, or phase-change chalcogenide) provides eutectic frustration or containerless/vapor stabilization.';
          }
        } else if (!hasOxy && ((fracs.S || 0) + (fracs.Se || 0)) > 0 && primaryFormerSum > 0 && nboPerT !== null && nboPerT > 2.0 && nboPerT <= 4.05) {
          statusCls = 'moderate';
          statusTitle = 'Superionic Ortho-Thio-Chalcogenide Glass / Mechanochemical Electrolyte';
          statusDesc = 'High sulfide/selenide polarizability stabilizes discrete PS₄³⁻, P₂S₇⁴⁻, or GeS₄⁴⁻ tetrahedral anions via mechanochemical ball-milling or rapid melt-quenching into superionic solid electrolytes.';
        } else if (nboPerT !== null && nboPerT > 2.5) {
          statusCls = 'poor';
          statusTitle = 'Highly Depolymerized Invert Melt / Non-Glass-Forming Modifier';
          statusDesc = 'High NBO/T (> 2.5) breaks 3D/chain connectivity into isolated orthosilicate/ionic units that crystallize rapidly.';
        } else if (nboPerT !== null && nboPerT > 1.5) {
          statusCls = 'moderate';
          statusTitle = 'Chain / Metasilicate Marginal Glass (High Modifier Depolymerization)';
          statusDesc = 'High modifier concentration (1.5 < NBO/T ≤ 2.5, e.g. CaSiO3 metasilicate chains) depolymerizes the 3D framework into chain/ring melts requiring rapid quenching or multicomponent frustration.';
        } else if (nboPerT !== null && nboPerT > 0 && nboPerT <= 1.5) {
          statusCls = 'optimal';
          statusTitle = 'Modified / Depolymerized Network Glass Window (Q³ Sheet / Polyhedral Glass)';
          statusDesc = 'Controlled modifier depolymerization (0 < NBO/T ≤ 1.5, e.g. Na2Si2O5 soda-silicate / borosilicate / thiophosphate glass) lowers liquidus temperature while preserving cross-linked polyhedral sheets/chains.';
        } else if (rMean < 2.35 && nc < 2.88) {
          statusCls = 'moderate';
          statusTitle = 'Underconstrained / Floppy Phase';
          statusDesc = 'Low cross-link density (<r> < 2.35, n_c < 2.88) yields floppy zero-frequency modes (polymeric chain/molecular melts such as Se- or S-rich chalcogenides).';
        } else if (rMean <= 2.60 && nc <= 3.50) {
          statusCls = 'optimal';
          statusTitle = 'Boolchand / Phillips–Thorpe Isostatic Optimal Glass Window';
          statusDesc = 'Mean coordination sits in the ideal stress-free / intermediate glass-forming window (2.35 ≤ <r> ≤ 2.60, n_c ≈ 3.0), maximizing glass-forming ability and suppressing crystallization enthalpy.';
        } else {
          if (rMean <= 2.75 && hasSoftBridge) {
            statusCls = 'optimal';
            statusTitle = 'Corner-Sharing Stressed-Rigid Network (Strong Oxide/Halide CRN Glass)';
            statusDesc = 'In 2-fold oxide/chalcogenide/halide networks (e.g. SiO2, BeF2, ZnCl2 with <r>=2.67), soft M–X–M bridge bond-angle fluctuations relax oxygen/halide bending constraints into an archetypal strong CRN glass.';
          } else {
            statusCls = 'moderate';
            statusTitle = 'Overconstrained / Stressed-Rigid Network';
            statusDesc = 'High coordination (<r> > 2.60, n_c > 3.50 without soft 2-fold bridges, e.g. a-Si, a-Ge, ta-C) introduces internal bond-angle strain, typically requiring vapor deposition, sputtering, or chemical amorphization.';
          }
        }

        nboValStr = isHeavyHalideGlass
          ? (halideToFormer !== null ? halideToFormer.toFixed(2) : '—')
          : (formerSum === 0 ? '—' : (nboPerT !== null ? nboPerT.toFixed(2) : '0.00'));
        nboSubStr = isHeavyHalideGlass
          ? 'MF₆–MF₈ polyhedral ratio'
          : (formerSum === 0
              ? 'No network former'
              : (nboPerT === null ? 'Fully polymerized' : (nboPerT === 0 ? 'Charge-compensated network' : (halideSublatticeCharge > 0 ? 'Oxyhalide sublattice separated' : 'Modifier depolymerization'))));
      }

      const gaugeX = Math.max(15, Math.min(345, 15 + ((rMean - 1.5) / 2.5) * 330));
      const isoLeft = 15 + ((2.35 - 1.5) / 2.5) * 330;
      const isoWidth = ((2.60 - 2.35) / 2.5) * 330;
      const gaugeSvg = `
        <svg viewBox="0 0 360 66" style="width:100%;max-width:440px;height:auto;display:block;margin-top:8px;">
          <rect x="15" y="20" width="${(isoLeft - 15).toFixed(1)}" height="14" rx="4" fill="#FEF08A"/>
          <rect x="${isoLeft.toFixed(1)}" y="20" width="${isoWidth.toFixed(1)}" height="14" fill="#34D399"/>
          <rect x="${(isoLeft + isoWidth).toFixed(1)}" y="20" width="${(345 - isoLeft - isoWidth).toFixed(1)}" height="14" rx="4" fill="#FDBA74"/>
          <line x1="${(15 + ((2.40 - 1.5) / 2.5) * 330).toFixed(1)}" y1="15" x2="${(15 + ((2.40 - 1.5) / 2.5) * 330).toFixed(1)}" y2="39" stroke="#065F46" stroke-width="1.5" stroke-dasharray="2,2"/>
          <polygon points="${gaugeX.toFixed(1)},18 ${(gaugeX - 6).toFixed(1)},8 ${(gaugeX + 6).toFixed(1)},8" fill="#0F172A"/>
          <text x="15" y="50" font-size="9.5" font-weight="bold" fill="#854D0E">Floppy (&lt;2.35)</text>
          <text x="${(isoLeft + isoWidth/2).toFixed(1)}" y="50" text-anchor="middle" font-size="9.5" font-weight="bold" fill="#065F46">Isostatic 2.40</text>
          <text x="345" y="50" text-anchor="end" font-size="9.5" font-weight="bold" fill="#9A3412">Stressed-Rigid (&gt;2.60)</text>
        </svg>
      `;

      regimeHtml = `
        <div class="calc-status-banner ${statusCls}">
          <div style="font-size:11px;font-weight:900;text-transform:uppercase;">Detected Regime: Covalent / Oxide / Chalcogenide / Halide Network</div>
          <div style="font-size:16px;font-weight:900;margin-top:2px;">${escapeHtml(statusTitle)}</div>
          <p style="font-size:12px;margin-top:4px;">${escapeHtml(statusDesc)}</p>
        </div>
        <div class="metric-grid">
          <div class="metric-box"><div class="m-lbl">Mean Coord. &lang;r&rang;</div><div class="m-val" style="color:#0369A1;">${rMean.toFixed(2)}</div><div class="m-sub">Isostatic target: 2.40</div></div>
          <div class="metric-box"><div class="m-lbl">Constraints n<sub>c</sub></div><div class="m-val" style="color:#4F46E5;">${nc.toFixed(2)}</div><div class="m-sub">3D DOF target: 3.00</div></div>
          <div class="metric-box"><div class="m-lbl">${escapeHtml(box3Label)}</div><div class="m-val">${nboValStr}</div><div class="m-sub">${nboSubStr}</div></div>
        </div>
        <div style="background:#F8FAFC;border:1px solid #E2E8F0;border-radius:8px;padding:10px 12px;margin-bottom:12px;">
          <strong style="font-size:11.5px;color:#0F172A;">Phillips&ndash;Thorpe Topological Rigidity Gauge</strong>
          ${gaugeSvg}
        </div>
      `;
    } else {
      // Metallic Alloy / BMG Candidate (12-CN Goldschmidt metallic radii take precedence)
      const METALLOIDS = new Set(['B','C','Si','P','Ge','As','Sb']);
      const METALLIC_RADII_12CN_PM = {
        Li:152, Be:112, B:88, C:77, Na:186, Mg:160, Al:143, Si:117, P:109,
        K:227, Ca:197, Sc:162, Ti:146, V:134, Cr:128, Mn:127, Fe:126, Co:125, Ni:125, Cu:128, Zn:134, Ga:135, Ge:122, As:120,
        Rb:248, Sr:215, Y:180, Zr:160, Nb:146, Mo:139, Ru:134, Rh:134, Pd:137, Ag:144, Cd:151, In:166, Sn:158, Sb:145,
        Cs:265, Ba:222, La:187, Ce:182, Pr:182, Nd:182, Sm:180, Eu:204, Gd:180, Tb:178, Dy:177, Ho:176, Er:175, Tm:174, Yb:194, Lu:173,
        Hf:159, Ta:146, W:139, Re:137, Os:135, Ir:136, Pt:139, Au:144, Hg:151, Tl:170, Pb:175, Bi:170, Th:180, U:156
      };
      const radii = {};
      const chis = [];
      let rBar = 0;
      let metalloidFrac = 0;
      syms.forEach(s => {
        const el = ELEM_BY_SYM[s.toLowerCase()];
        const r = METALLIC_RADII_12CN_PM[s] || FALLBACK_RADII_PM[s] || (el && el.atomic_radius_pm) || 140;
        radii[s] = r;
        rBar += fracs[s] * r;
        if (el && el.electronegativity_pauling) chis.push(Number(el.electronegativity_pauling));
        if (METALLOIDS.has(s)) metalloidFrac += fracs[s];
      });
      let sumSq = 0;
      syms.forEach(s => {
        const diff = 1.0 - radii[s] / Math.max(1e-6, rBar);
        sumSq += fracs[s] * diff * diff;
      });
      const deltaPct = 100.0 * Math.sqrt(sumSq);
      const deltaChi = chis.length >= 2 ? (Math.max(...chis) - Math.min(...chis)) : 0;
      const nComp = syms.length;
      const metPct = metalloidFrac * 100.0;
      const inMetalloidWindow = metPct >= 12.0 && metPct <= 35.0;

      let statusCls = 'poor';
      let statusTitle = 'Poor Glass Former (Rapid Crystallization)';
      let statusDesc = 'Single-component or minimal-mismatch metallic alloy lacks topological frustration and crystallizes into FCC/BCC/HCP lattices unless quenched at >10^8 K/s.';
      const isPureSBlockMetal = syms.every(s => S_BLOCK_METALS.has(s));
      if (isPureSBlockMetal) {
        statusCls = 'poor';
        statusTitle = 'Alkali / Alkaline-Earth s-Block Metal (Rapid Metallic Crystallization)';
        statusDesc = 'Pure s-block alkali/alkaline-earth metals and simple s-block mixtures (e.g. Na, K, Li, NaK) possess isotropic free-electron potentials with minimal nucleation barriers and crystallize rapidly unless mixed with transition metals/metalloids (e.g. Mg-Cu-Y, Ca-Mg-Zn).';
      } else if (metPct > 35.0) {
        statusCls = 'poor';
        statusTitle = 'Metalloid-Excess Intermetallic / Semiconductor Alloy (Vapor Quench Required)';
        statusDesc = 'Metalloid content (>35 at.% B, C, Si, P, Ge, As, Sb) exits the ~15–25 at.% deep-eutectic metal–metalloid BMG window into directional silicide/boride line compounds or doped semiconductor alloys requiring vapor co-deposition (Rc,eff > 10^8 K/s).';
      } else if (nComp >= 3 && (deltaPct >= 9.0 || (deltaPct >= 6.0 && inMetalloidWindow))) {
        statusCls = 'optimal';
        statusTitle = 'High BMG Glass-Forming Ability (Satisfies Inoue & Egami Rules)';
        statusDesc = 'Multicomponent packing (N >= 3), large atomic-size mismatch (delta) / metalloid p-d bonding (12–35 at.%), and electronegativity spread frustrate periodic nucleation into cm-scale BMGs.';
      } else if (nComp >= 2 && (deltaPct >= 6.0 || inMetalloidWindow)) {
        statusCls = 'moderate';
        statusTitle = 'Moderate / Marginal Metallic Glass Former (Ribbon / Thin BMG)';
        statusDesc = 'Binary or moderate-mismatch alloy typically forms metallic glass ribbons via melt spinning (Rc ~ 10^4–10^6 K/s) or marginal mm-scale rods near deep eutectics.';
      }

      const gX = Math.max(15, Math.min(345, 15 + (Math.min(20, deltaPct) / 20.0) * 330));
      const critX = 15 + (12.0 / 20.0) * 330;
      const margX = 15 + (6.0 / 20.0) * 330;
      const gaugeSvg = `
        <svg viewBox="0 0 360 66" style="width:100%;max-width:440px;height:auto;display:block;margin-top:8px;">
          <rect x="15" y="20" width="${(margX - 15).toFixed(1)}" height="14" rx="4" fill="#FCA5A5"/>
          <rect x="${margX.toFixed(1)}" y="20" width="${(critX - margX).toFixed(1)}" height="14" fill="#FDE047"/>
          <rect x="${critX.toFixed(1)}" y="20" width="${(345 - critX).toFixed(1)}" height="14" rx="4" fill="#34D399"/>
          <line x1="${critX.toFixed(1)}" y1="15" x2="${critX.toFixed(1)}" y2="39" stroke="#065F46" stroke-width="1.5" stroke-dasharray="2,2"/>
          <polygon points="${gX.toFixed(1)},18 ${(gX - 6).toFixed(1)},8 ${(gX + 6).toFixed(1)},8" fill="#0F172A"/>
          <text x="15" y="50" font-size="9.5" font-weight="bold" fill="#991B1B">Crystal (&lt;6%)</text>
          <text x="${((margX + critX)/2).toFixed(1)}" y="50" text-anchor="middle" font-size="9.5" font-weight="bold" fill="#854D0E">Ribbon (6–12%)</text>
          <text x="345" y="50" text-anchor="end" font-size="9.5" font-weight="bold" fill="#065F46">Inoue BMG (&ge;12%)</text>
        </svg>
      `;

      regimeHtml = `
        <div class="calc-status-banner ${statusCls}">
          <div style="font-size:11px;font-weight:900;text-transform:uppercase;">Detected Regime: Metallic Alloy / BMG Candidate</div>
          <div style="font-size:16px;font-weight:900;margin-top:2px;">${escapeHtml(statusTitle)}</div>
          <p style="font-size:12px;margin-top:4px;">${escapeHtml(statusDesc)}</p>
        </div>
        <div class="metric-grid cols-4">
          <div class="metric-box"><div class="m-lbl">Size Mismatch <span style="text-transform:none;">&delta;</span></div><div class="m-val" style="color:#C2410C;">${deltaPct.toFixed(1)}%</div><div class="m-sub">Inoue target &ge;12%</div></div>
          <div class="metric-box"><div class="m-lbl">Components N<sub>comp</sub></div><div class="m-val">${nComp}</div><div class="m-sub">Inoue rule &ge;3</div></div>
          <div class="metric-box"><div class="m-lbl"><span style="text-transform:none;">&Delta;&chi;</span> Pauling</div><div class="m-val">${deltaChi.toFixed(2)}</div><div class="m-sub">Mixing enthalpy proxy</div></div>
          <div class="metric-box"><div class="m-lbl">Metalloid Content</div><div class="m-val">${metPct.toFixed(1)}%</div><div class="m-sub">B, C, Si, P, Ge, As, Sb</div></div>
        </div>
        <div style="background:#F8FAFC;border:1px solid #E2E8F0;border-radius:8px;padding:10px 12px;margin-bottom:12px;">
          <strong style="font-size:11.5px;color:#0F172A;">Inoue &amp; Egami Topological Frustration Gauge (&delta;% vs. Critical Threshold)</strong>
          ${gaugeSvg}
        </div>
      `;
    }

    // Closest Experimentally Verified Systems in DB (Cosine Similarity of Atomic Fractions)
    const scored = ALL_SYSTEMS_LIST.map(sys => {
      const ef = sys.el_fracs || {};
      let dot = 0, n1 = 0, n2 = 0;
      const allK = new Set([...syms, ...Object.keys(ef)]);
      allK.forEach(k => {
        const a = fracs[k] || 0;
        const b = ef[k] || 0;
        dot += a * b;
        n1 += a * a;
        n2 += b * b;
      });
      const cosSim = (n1 > 0 && n2 > 0) ? (dot / (Math.sqrt(n1) * Math.sqrt(n2))) : 0;
      return { sys, cosSim };
    }).filter(x => x.cosSim > 0.15).sort((a, b) => b.cosSim - a.cosSim).slice(0, 6);

    const matchesHtml = scored.length ? scored.map(({ sys, cosSim }) => {
      const leadEl = escapeHtml(sys.elements[0] || syms[0]);
      const safeF = escapeHtml(String(sys.formula).replace(/\\/g, '\\\\').replace(/'/g, "\\'"));
      const clsToken = escapeHtml((sys.material_class || '').split(' ')[0]);
      return `
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;padding:8px 10px;background:#F8FAFC;border:1px solid #E2E8F0;border-radius:7px;margin-top:6px;">
          <div>
            <strong style="font-size:13px;color:#0F172A;">${escapeHtml(sys.formula)}</strong>
            <span class="class-badge ${clsToken}" style="margin-left:6px;">${escapeHtml(sys.material_class)}</span>
            <span style="font-size:11px;color:#475569;margin-left:6px;">Similarity: <strong>${(cosSim * 100).toFixed(0)}%</strong></span>
            <div style="font-size:11px;color:#64748B;margin-top:2px;">${escapeHtml(sys.synthesis_regime_label || sys.synthesis_regime)} &bull; DOI: ${escapeHtml(sys.reference_doi)}</div>
          </div>
          <button onclick="openDrawer('${leadEl}'); inspectSystemStructure('${safeF}');" style="padding:4px 10px;font-size:11px;font-weight:800;color:#0F766E;background:#F0FDFA;border:1.5px solid #14B8A6;border-radius:5px;cursor:pointer;">
            Inspect S(Q) &amp; g(r) &rarr;
          </button>
        </div>
      `;
    }).join('') : `<div style="font-size:12px;color:#64748B;margin-top:6px;">No close stoichiometric matches found in catalog.</div>`;

    const compPills = syms.map(s => `<span class="sro-badge" role="button" tabindex="0" style="cursor:pointer;" onclick="openDrawer('${escapeHtml(s)}')">${escapeHtml(s)}: ${(fracs[s] * 100).toFixed(1)} at.%</span>`).join(' ');

    out.innerHTML = `
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:10px;">
        <h3 style="font-size:17px;font-weight:900;color:#0F172A;">Analysis for <code>${escapeHtml(rawFormula)}</code></h3>
        <div style="display:flex;gap:5px;flex-wrap:wrap;">${compPills}</div>
      </div>
      ${regimeHtml}
      <div style="margin-top:8px;">
        <strong style="font-size:12px;color:#0F172A;text-transform:uppercase;display:inline-flex;align-items:center;gap:6px;flex-wrap:wrap;">Closest Experimentally Verified Systems in <code>amorphous_materials.db</code> <span class="dp-pill dp-real">&#9679; Real Data</span></strong>
        ${matchesHtml}
      </div>
    `;
  };

  // Initialize on load
  buildGrid();
  applyFilters();
})();
</script>
</body>
</html>
"""


def build_interactive_html(json_path: Path = DEFAULT_JSON, output_html: Path = DEFAULT_HTML) -> None:
    with open(json_path, "r", encoding="utf-8") as f:
        payload = json.load(f)

    # Deduplicate per-system structural_characterization curves into a top-level map
    # keyed by formula so each system's 100-point S(Q)/g(r)/P(theta) curves are stored
    # once in index.html instead of once per constituent element (~60% smaller HTML).
    systems_sro_by_formula = dict(payload.get("systems_sro_by_formula") or {})
    max_occ = 1
    si_count = 0
    count_full = 0
    count_half = 0
    count_none = 0
    count_tet = 0
    cat_counts: dict[str, int] = {}
    for el in payload.get("elements", []):
        occ = int(el.get("occurrence_count", 0))
        if occ > max_occ:
            max_occ = occ
        if el.get("symbol") == "Si":
            si_count = occ
        fm = el.get("fill_mode")
        if fm == "full":
            count_full += 1
        elif fm == "half":
            count_half += 1
        else:
            count_none += 1
        if el.get("has_tetrahedral_motif"):
            count_tet += 1
        cat_code = el.get("category_code", "")
        if cat_code:
            cat_counts[cat_code] = cat_counts.get(cat_code, 0) + 1
        sro_sum = el.get("structural_characterization_summary")
        if isinstance(sro_sum, dict):
            sro_sum.pop("prototype_characterization", None)
        for s in el.get("verified_systems", []):
            sc = s.pop("structural_characterization", None)
            if isinstance(sc, dict) and "diffraction_sq" in sc:
                systems_sro_by_formula[s["formula"]] = sc
    payload["systems_sro_by_formula"] = systems_sro_by_formula

    meta = payload.get("metadata", {})
    total_sys = int(meta.get("total_verified_amorphous_systems", len(systems_sro_by_formula)))
    count_active = count_full + count_half

    cls_counts = {}
    for item in meta.get("class_summary", []):
        if isinstance(item, dict) and "class" in item:
            cls_counts[item["class"]] = int(item.get("cnt", 0))

    reg_counts = {}
    for item in meta.get("synthesis_regime_summary", []):
        if isinstance(item, dict) and "synthesis_regime" in item:
            reg_counts[item["synthesis_regime"]] = int(item.get("cnt", 0))

    bench_count = sum(
        1
        for sc in systems_sro_by_formula.values()
        if isinstance(sc, dict)
        and (sc.get("provenance") or {}).get("overall_type") == "direct_experimental_benchmark"
    )

    compact_json = json.dumps(payload, separators=(",", ":"), ensure_ascii=False).replace("</", "<\\/")
    html_content = (
        HTML_TEMPLATE.replace("__TOTAL_SYS__", str(total_sys))
        .replace("__COUNT_FULL__", str(count_full))
        .replace("__COUNT_HALF__", str(count_half))
        .replace("__COUNT_NONE__", str(count_none))
        .replace("__COUNT_ACTIVE__", str(count_active))
        .replace("__COUNT_TET__", str(count_tet))
        .replace("__COUNT_CAT_1A__", str(cat_counts.get("primary_tetrahedral_former", 0)))
        .replace("__COUNT_CAT_1B__", str(cat_counts.get("bridging_anion_former", 0)))
        .replace("__COUNT_CAT_2A__", str(cat_counts.get("conditional_tetrahedral_intermediate", 0)))
        .replace("__COUNT_CAT_2B__", str(cat_counts.get("oxide_chalcogenide_intermediate", 0)))
        .replace("__COUNT_CAT_2C__", str(cat_counts.get("metallic_cluster_intermediate", 0)))
        .replace("__COUNT_OXIDE__", str(cls_counts.get("Oxide", 0)))
        .replace("__COUNT_CHALC__", str(cls_counts.get("Chalcogenide", 0)))
        .replace("__COUNT_MG__", str(cls_counts.get("Metallic Glass", 0)))
        .replace("__COUNT_COV__", str(cls_counts.get("Covalent Network", 0)))
        .replace("__COUNT_HALIDE__", str(cls_counts.get("Halide", 0)))
        .replace("__COUNT_BULK__", str(reg_counts.get("bulk_melt_quenched", 0)))
        .replace("__COUNT_RIBBON__", str(reg_counts.get("rapid_quenched_ribbon", 0)))
        .replace("__COUNT_VAPOR__", str(reg_counts.get("vapor_thin_film", 0)))
        .replace("__COUNT_CHEM__", str(reg_counts.get("chemical_solid_state", 0)))
        .replace("__COUNT_BENCH__", str(bench_count))
        .replace("__MAX_OCC__", str(max_occ))
        .replace("__SI_COUNT__", str(si_count))
        .replace("__AMORPHOUS_DATA_JSON__", compact_json)
    )

    with open(output_html, "w", encoding="utf-8") as f:
        f.write(html_content)

    size_kb = output_html.stat().st_size / 1024.0
    print(f"[Step 6C] Built interactive application: {output_html} ({size_kb:.1f} KB)")


def main() -> None:
    parser = argparse.ArgumentParser(description="Compile self-contained interactive Amorphous Periodic Table HTML.")
    parser.add_argument("-i", "--input", default=str(DEFAULT_JSON), help="Path to 118-element JSON")
    parser.add_argument("-o", "--output", default=str(DEFAULT_HTML), help="Output HTML path")
    args = parser.parse_args()
    build_interactive_html(Path(args.input), Path(args.output))


if __name__ == "__main__":
    main()
