# RC3 notice

NUPACK is license-disabled; disregard historical instructions to enable it. Mixed-material structures cannot be calculated in this release. All local and separately installed ViennaRNA workflows otherwise retain their existing scope. English preview includes primary static labels and offset direction/preview; other UI remains partly Chinese.

# English user guide — RC3

## Desktop workflow

Use `python desktop.py` for the original Chinese workflow, or `python desktop.py --english-labels` for the static-label preview. The following map helps with remaining option values and dynamic messages.

| Page | Purpose |
|---|---|
| 1 项目 / 靶标 | Project / target: enter one DNA/RNA aptamer, material, ligand, target unit, Kd with source and volumes. |
| 2 序列 / 变体 | Design: reference window, edit modes and offset dialog. |
| 3 条件 / 判据 | Conditions: backend, concentrations, salts, criteria and guide profile. |
| 4 候选 / 连续优化 | Results: filter, select, drag-select region, refine and continue batches. |
| 5 导出 / 说明 | Export: full model ZIP, selected record and help. |

1. Select `ATP 27 nt` in the preset menu and click 载入所选预设（重置参数） (Load preset). For an independent application, choose 自定义项目 (Custom project), enter a sequence and verify its original affinity source. Material is DNA or RNA; T/U are not automatically interchanged. Kd can be omitted for design-only runs.
2. In page 2, choose the aptamer start and length range for reference windows. A window uses 1-based coordinates in aptamer 5′→3′ order. Reference blocker cores are reverse complements. Manual edits use original blocker 5′ coordinates: `sub:5:A`, `ins:8:TT`, `del:5:1`, `replace:5:2:AGT`; combine with semicolons. Automatic mismatch mode 最多N个 means up to N new substitutions, 恰好N个 means exactly N new substitutions, plus the independent parent/reference control. 0 consecutive cap means unrestricted.
3. In page 3 choose the backend and conditions. Local NN reference and complete structure-engine estimates are distinct. Verify requested/effective conditions, particularly Mg. Set the blank maximum, total free minimum, net increase minimum and displacement minimum; optional guide and affinity-source gates affect overall status. No Kd or unavailable estimate means NA.
4. Click 扫描参考链 (Scan reference) or 错位互补设计 · 固定Blocker总长 (Offset design). For the 404-record ATP example, select total length 24, core 8–24, start 1–0, tails T, 5′端 / 3′端分别 (each terminal direction), local NN, explicitly allow local Kd with tails ignored, blank ≤5%, total free ≥90%. 仅5′端 = 5′ only; 仅3′端 = 3′ only; 所有分配（含双端） = all tail splits. The 24-nt no-tail reference is not duplicated. The displayed number counts design records, not distinct sequences.
5. Click 生成并计算第一批 (Run first batch). The results page shows the batch and history. 继续下一批 (Next batch) processes more. Selecting a record then 优化选中候选 (Refine selection) brings the exact parent edit/tail state into the continuous panel. Drag-select reference B positions; Shift+drag appends disjoint regions. Adjust edits or tails and recalculate without returning to prior pages. Batch preview may be a lower bound for complex inherited edits; no silent truncation. Do not assume designed unpaired tails remain unpaired experimentally.
6. All candidates remain in export even when a display filter is applied. 全部候选 = all; 背景达标 = blank passes; 全部模型判据达标 = model criteria pass; 综合模型达标 = overall model pass; 待计算 = needs calculation; 未达标 = not met; 错位：无额外连续配对 = no additional continuous WC run by sequence diagnostic. The Pareto frontier is a trade-off summary, not a validation claim.
7. Page 5 exports the selected batch and associated figures. Page 4 导出全部历史 (Export history) writes all saved batches and their config snapshots. Export before closing. Unfinished jobs are marked `has_more=true`; restoring the original iterator from ZIP is not supported. `design_sha256` distinguishes same legacy candidate ID with different tails or provenance. Compare numeric records using full configuration and affinity source.

## Commands

`python desktop.py --version` reports the package version. `python unified_cli.py --help` documents bounded CLI options. A source config with schema v0.6 is still valid in RC3. Keep version-specific outputs separate from historical 0.7.3 examples. For new applications do not reuse target Kd or assay settings without evidence.

## Interpret outcomes

- `MODEL_CRITERIA_MET_UNVALIDATED`: all required model criteria passed, not experimental validation.
- `NOT_MET`: at least one required criterion failed.
- `NEEDS_CALCULATION`: no failing required criterion but at least one required value is missing.
- `engine_status`: specific backend calculation result; partial failures remain in the report and are counted in `Run_provenance.json`. `--strict-engine` is useful in automated scripts.

See MODEL_SCOPE.md for the scientific assumptions and RELEASE_GATES.md for remaining publication gates.
