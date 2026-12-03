# RC3 notice

NUPACK disabled pending separate authorization; underlying competition and local NN models unchanged. External OTA benchmark indicates sizable affinity errors; no biological release validation.

# Scientific model and interpretation (unchanged in RC3)

The primary screening route in `aptcas/unified.py` evaluates a design, obtains an applicable KdB, then uses `competition_curve` in `aptcas/small_molecule.py`. The recognition model assumes mutually exclusive 1:1 association:

- A + B ⇌ AB (KdB), A + L ⇌ AL (KdL).
- For free aptamer a, AB = B_total*a/(KdB+a); AL = L_total*a/(KdL+a); A_total = a + AB + AL. All concentrations in the solver are nM. Input target dose is converted to recognition concentration using sample / recognition volumes. Kd is not diluted.
- Blank free B = 100*(B_total−AB_blank)/B_total; total free B = 100*(B_total−AB_target)/B_total; net increase = total minus blank (percentage points); displacement = 100*(AB_blank−AB_target)/AB_blank when denominator is valid.
- The feasibility bound is conditional on this exclusive equilibrium and supplied parameters. It is not a physical upper bound on all biosensor architectures. No target-dependent folding, ternary complexes, direct displacement pathway, immobilized leakage, washing, Cas capture or signal-generation kinetics are included in this primary model. Legacy modules remain separate.
- Local NN uses isolated DNA complementary core; Kd from a full ensemble or a user-supplied value is a different source. A full nuclear-acid structure backend does not model protein/small-molecule-induced aptamer conformational changes. Use requested/effective conditions and `KdB_source` to interpret outputs. `ENSEMBLE_*_REDUCED_MODEL` is a reduced-model mapping, not direct ligand response validation.
- Guide design checks sequence compatibility and designed/MFE unpaired topology, not Cas activation, activity, background or biochemical accessibility. The chosen CRISPR profile and sequence requirements need experimental verification.
- Different designs may produce the same chemical sequence; preserve coordinate provenance and count unique sequence and design records separately. Do not compare two backend sources as if they were equivalent.

RC1 changes are release engineering, provenance, validation and user-interface/documentation work. The equilibrium equations, affinity mapping, reference/offset enumeration, and Cas compatibility scoring remain the same as 0.7.3 for valid inherited cases. No measured release data have been synthesized or added.
