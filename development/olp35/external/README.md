# External evidence for GJ798

The retained catalogue rows and archive responses support the stellar parameters and data-access assessment in this checkpoint. They are external observations and literature findings; the new orbital fits are in `../orbits/`.

## Independent velocity data remain unavailable

Tuomi et al. (2019), *Frequency of planets orbiting M dwarfs in the Solar neighbourhood*, arXiv:1906.04644v2, Table 8, lists 25 PFS measurements for GJ798, alongside 27 HARPS measurements. The downloaded paper and source archive did not supply the underlying PFS epoch velocities and errors, and targeted public searches did not locate them. This is a documented access gap. It does not establish that the measurements are unobtainable or that no other observations exist. The downloaded source archive contained TeX and figures; no epoch-RV table was recovered. `Tuomi2019_GJ798_locators.json` preserves the relevant local text locators and source PDF hash.

The ESO searches found FEROS and XSHOOTER observations, each confined to one night. Such visits cannot establish a 27-day orbit. The 16 Gaia radial-velocity standard-star measurements recovered for this target all have instrument code H (HARPS), so they are not an independent instrument. A failed HARPS-N archive request is recorded as an access failure, not a zero-observation count. Other bounded catalogue and position searches are detailed in `GJ798_external_evidence.json`.

## Stellar parameters used conditionally

Luck (2018), *Abundances in the Local Region. III. Southern F, G, and K Dwarfs*, AJ155,111, Table 2, gives an adopted mass of 0.57 solar masses for HD196877, with model values of 0.56 and 0.58. The catalogue's 0.02 field is a model range. It is not a standard deviation and is not used as one. Source: https://doi.org/10.3847/1538-3881/aaa9b5 ; retained table `luck2018_mass_gj798.tsv`, CDS catalogue J/AJ/155/111/table2.

Gaia source6471497502884511232 has parallax81.0279mas with formal error0.0228mas in the recovered DR3 row. Simple inversion gives12.34143pc. This number does not include zero-point or other systematic corrections. The row and originating query are in `gaia_dr3_gj798.tsv`. The alias association HD196877/GJ798/HIP102186 is independently visible in SIMBAD: https://simbad.idia.ac.za/simbad/sim-id?Ident=HD%20196877 .

Houdebine et al. (2016), ApJ822,97, Table 7, report projected rotation P/sin(i)=21.70 days with asymmetric3-sigma limits -6.60/+15.00 days. This is inferred from line broadening and stellar radius, rather than a direct photometric rotation period. It does not exclude a rotation interpretation near27 days. Source: https://doi.org/10.3847/0004-637X/822/2/97 ; `houd2016_gj798.tsv`.

## Data needed to complete independent GJ798 testing

The useful next input is the PFS table with observing epochs, the stated time system, radial velocities, formal uncertainties, instrument configurations, quality flags and available activity indicators. Its original source and reduction version must accompany it. No message or data request has been sent to the authors in this task. When supplied, preserve the HARPS-selected frequency before examining the PFS outcomes; fit an independent PFS zero point and noise model and report both a fixed-frequency transfer test and a clearly separate exploratory scan.

Proxima's recovered ESPRESSO series is in `../espresso/inputs/`. It provides an external-instrument known-planet control for Proxima, not evidence about GJ798.
