# Decisions and assumptions

Format: **ID – decision** – reason (alternative considered). Date added.

## Conventions
- **C1 – SI units inside all code** – avoids conversion errors; field units converted on input. 2026-10-22
- **C2 – Standard conditions 15 °C, 1 atm** – UK convention; other conventions (e.g. 60 °F, Scafidi et al., 2023) converted before comparison. 2026-10-22
- **C3 – Standard conditions differ between sources** – Heinemann uses 60 °F and 1 atm (kscf; H2 0.0851 kg/m³). D-factors are converted on that basis. 2026-10-29

## Data & Decisions
- **D1 – HHVs from Scafidi et al. (2023) Table 2** – consistency with validation tool (cross-check Bossel, 2003). 2026-10-22
- **D2 – CoolProp reference equations of state** – same as Scafidi et al. (2023). 2026-10-22
- **D3 – Per-well data from Heinemann et al. (2025) Table 1** – wellbore diameter, skin, D-factor and BHP limits for the 29 wells modelled there. Diameters are wellbore, not tubing (tubing size remains a data gap). 2026-10-29
- **D4 – Tubing base case 7 in, range 2–8 in** – Rough's tubing size is unpublished (data gap); 7 in is the tubing at Hatfield Moors and Grijpskerk cited by Scafidi et al. (2023); the 2, 4, 6 and 8 in sizes they tested form the sensitivity. Roughness 0.0006 in (Scafidi et al., 2023). 2026-11-11
- **D5 – PL150 data gaps filled with assumed ranges** – wall thickness 0.75 in (0.625–1.0), roughness 18 µm (5 µm coated to 46 µm bare steel), seabed temperature 10 °C (5–15); only the length (29 km) and outside diameter (36 in) are published (Centrica, 2006). Tested in the low/high runs. 2026-12-22

## Assumptions
- **A1 – Pure gases, no H2/CH4 mixing** – as Scafidi et al. (2023); limitation for discussion. 2026-10-22
- **A2 – Closed volumetric reservoir, no aquifer** – Rough is a closed gas field. 2026-10-22
- **A4 – BHP limits fixed at the historic natural-gas envelope** – as Heinemann et al. (2025); treated as a reservoir constraint, not infrastructure. 2026-10-29
- **A6 – Non-Darcy D recalculated for H2** – D ∝ M/μ (Lee and Wattenbarger, 1996; Scafidi et al., 2023, eq. 5); Heinemann et al. (2025) kept methane values. 2026-10-30
- **A8 – Isothermal reservoir at 91.5 °C** – injected gas reaches reservoir temperature near the well (Heinemann et al., 2025, s.2.2) (alternative: thermal tank model). 2026-10-29
- **A9 – Single tank, pore volume fixed from methane GIIP at p_i, reused for hydrogen; rock and water compressibility neglected** – data available only as GIIP (Scafidi et al., 2023, Table 1). Limitation: Heinemann et al. (2025) show pressure support from the Carboniferous underburden and compartmentalisation (alternative: two-tank model as a sensitivity case). 2026-10-29
- **A10 – Material balance solved exactly from density** – p(ρ, T) from the reference equation of state, so p/Z needs no iteration (Lee and Wattenbarger, 1996). 2026-10-29
- **A11 – Field-average formation properties for every well** – k = 75 mD, h = 95 ft (Scafidi et al., 2023, Table 1); per-well skin and D carry the differences between wells. Absolute permeability used (no relative permeability). 2026-10-30
- **A12 – Pseudosteady-state radial inflow, circular drainage area, r_e = 1500 m** – Houpeurt (1959); Lee and Wattenbarger (1996); r_e as Scafidi et al. (2023). 2026-10-30
- **A13 – Reference gas for Table 1 D-factors taken as methane** – Heinemann's in-situ gas was modelled as 82 % CH4 / 18 % C2H6; methane properties used for scaling. 2026-10-30
- **A14 – Tubing temperature: arithmetic average of wellhead (15 °C, assumed) and reservoir temperature** – as Scafidi et al. (2023); no Joule–Thomson or wellbore heat-transfer model (alternative: Ramey-type heat transfer as a sensitivity case). 2026-11-11
- **A15 – One tubing string, the same in every well, vertical (MD = TVD = 9000 ft)** – completions unpublished; as Scafidi et al. (2023). 2026-11-11
- **A16 – Kinetic-energy (acceleration) term neglected in the tubing** – as Scafidi et al. (2023) and Lee and Wattenbarger (1996). 2026-11-11
- **A17 – Tubing solved with the average temperature and Z method as printed by Scafidi et al. (2023), not their supplementary code** – the code departs from the printed equations in four places (validation/scafidi2023.py); RK4 integration used as the reference (V2.3). 2026-11-11
- **A18 – Pipeline steady, isothermal at seabed temperature and horizontal**; riser height and kinetic energy neglected – general flow equation in SI with real-gas Z R T at Menon's average pressure (Menon, n.d., eqs. 2.8 and 2.25) (alternative: Weymouth or Panhandle, rejected as fitted to natural gas). The riser's gas column is small for methane and negligible for hydrogen; check against the water depth before results are frozen. 2026-12-22
- **A19 – Pipeline friction from Swamee and Jain (1976)** – explicit form of Colebrook-White, within 2 % over Re 10⁴–10⁸ and ε/D 10⁻⁶–10⁻³ (test_swamee_jain_matches_colebrook). 2026-12-22
- **A20 – Hydrogen MAOP of the converted PL150**: 137.9 barg base, 2,220 psig high – IGEM/TD/1 Supplement 2 (Cosham et al., 2022); ASME B31.12-2014 para. PL-3.21 (Option A required for a converted line). Applied by network.py as constraint K3. The natural-gas rating is unpublished, so the 54–69 % scaling (pipeline.hydrogen_maop) is kept for discussion only. 2026-12-22
- **A21 – Erosional velocity (API RP 14E, C = 100)** reported as a warning only – empirical and unvalidated for hydrogen (constraint K4). 2026-12-22

## Corrections
- **X1 – inputs.py rejects unknown units** – unconverted HHV gave zero energy values. 2026-10-22
- **X2 – MMSCF factor (28,316.85 m³) is at 60 °F, 14.696 psia, not 15 °C, 1 atm** – about 0.2 % on GIIP and the pore volume; accepted and logged, not corrected. 2026-10-29




