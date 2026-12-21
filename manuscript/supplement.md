# Supporting information

## An inherited CD274 splice deletion preserves receptor-contact sequences but removes structural support

Danila Zolotarev · Research Article

### Scope

All measurements use wild-type reference sequences and structures. The patient allele, RNA outcome and functional assays were reported by Johnson et al. (2024), DOI 10.1084/jem.20231704.

### Reproduction

From the project directory, run `bash scripts/run_all.sh` using the supplied conda environment. The exact Linux package versions are pinned in `conda-linux-64.lock.txt`, and the source manifest identifies the frozen inputs. The workflow limits numerical libraries to two threads and runs the contact audit and its independent checks on the cached structures.

### Transcript and residue mapping

RefSeq NM_014143.4 contains the CDS at record positions 70–942, producing NP_054862.1. CDS removal uses zero-based Python slices `cds[:529] + cds[682:]`, deleting one-based coding positions 530–682 inclusively. Translation produces the exact sequence `canonical[:176] + canonical[227:]`. These assertions guard against off-by-one and splice-phase errors. A patient RNA deletion is not simulated by deleting an arbitrary set of complete codons. The new FASTA preserves the full 239-residue reconstructed sequence; all figures continue to use canonical precursor numbering.

Biopython MMCIFParser uses `auth_chains=False, auth_residues=False`; coordinates consequently carry mmCIF label identifiers. Construct polymer sequences are locally aligned to the canonical sequence. An exact canonical 18–239 substring in 3BIS supplies an independent mapping check. Terminal expression tags and mouse PD-L1 are excluded by mapped length/identity. Standard protein residues with positive atom occupancy are retained. Disordered atoms use the parser's selected conformer (highest occupancy; parser selection on a tie). Hydrogens, deuterium, water and non-protein ligands are excluded. A native C2 contact is an unordered intrachain residue pair within positions 133–225, separated by more than two canonical sequence positions, with any heavy atoms within the selected cutoff. No biological assembly or crystallographic-neighbour contact is inferred.

The designed controls start at every integer from 133 through 188 and end at start + 50. A severed disulfide means exactly one member of an annotated cysteine pair lies inside a window; removing both members is recorded separately. Contact loss requires either residue in a window; contact cutting requires exactly one. All coordinate copies are reported descriptively. There are no confidence intervals, p-values, training sets or computed pathogenicity scores in this study. No free-energy predictor, docking program or mutant AlphaFold run was used.

### Clinical accession and evidence strength

ClinVar record VCV003906943.1 (variation 3906943; associated RCV005431032.1) has a literature-only pathogenic assertion with no assertion criteria provided. It points to Johnson et al.; it is not an independent replication or an expert-panel classification. Disease accessions are OMIM 621235 (autoimmune disease, multisystem, infantile-onset, 5) and CD274 OMIM 605402. The transcript consequence and protein loss-of-function interpretation are anchored to the primary report.

### Table S1. Complete ectodomain-coordinate audit

| PDB / label chain | Resolution (Å) | Observed C2 / deleted | Lost / total C2 contacts, 5 Å | Cut contacts, 5 Å | Cys S–S (Å) |
| --- | --- | --- | --- | --- | --- |
| 3BIK / A | 2.650 | 93 / 51 | 199 / 255 | 130 | 2.051 |
| 3BIS / A | 2.640 | 93 / 51 | 187 / 242 | 121 | 2.076 |
| 3BIS / B | 2.640 | 93 / 51 | 196 / 253 | 128 | 2.055 |
| 3FN3 / A | 2.700 | 93 / 51 | 191 / 249 | 123 | 2.023 |
| 3FN3 / B | 2.700 | 93 / 51 | 205 / 264 | 133 | 2.043 |
| 4Z18 / A | 1.952 | 93 / 51 | 194 / 249 | 125 | 2.057 |
| 4Z18 / B | 1.952 | 93 / 51 | 196 / 251 | 130 | 2.044 |

All C2 domains contain 93 observed residues; the clinical interval contains 51 observed residues. “Cut” is the retained/deleted subset of lost contacts. All counts concern native experimental references. Entries 3BIK and 3BIS share the Lin et al. publication; 4Z18 has no linked primary article. Full threshold-dependent values and endpoint distances are in results/structure_audit.csv.

### Table S2. Interface sensitivity at three heavy-atom cutoffs

| PDB / ligand label chain | Partner | 4 Å | 5 Å | 6 Å | Deleted |
| --- | --- | --- | --- | --- | --- |
| 3BIK / A | mouse PD1 | 14 | 21 | 27 | 0 |
| 4ZQK / A | human PD1 | 17 | 22 | 26 | 0 |
| 5X8L / A | atezolizumab | 23 | 28 | 34 | 0 |
| 5X8L / D | atezolizumab | 22 | 27 | 36 | 0 |
| 5X8L / G | atezolizumab | 22 | 28 | 35 | 0 |
| 5X8L / J | atezolizumab | 21 | 29 | 35 | 0 |
| 5X8L / M | atezolizumab | 21 | 27 | 35 | 0 |
| 5XXY / C | atezolizumab | 22 | 28 | 33 | 0 |

Counts are unique ligand residues. PDB label-chain pairs are 4ZQK A–B (human receptor), 3BIK A–B (mouse receptor), and 5XXY C–A/B (atezolizumab). The deposited 5X8L assemblies pair PD-L1 with Fab light/heavy chains as A–B/C, D–E/F, G–H/I, J–K/L and M–N/O. The 5X8L construct has Gln47Glu; the 5XXY ligand maps identically to canonical PD-L1 across its aligned IgV region. None of these contacts was measured on the deleted protein.

### Table S3. Regional wild-type confidence

| Region | n | Mean pLDDT | >90 | >70–90 | >50–70 | ≤50 |
| --- | --- | --- | --- | --- | --- | --- |
| full | 290 | 88.25 | 205 | 40 | 40 | 5 |
| IgV | 109 | 96.05 | 105 | 4 | 0 | 0 |
| C2 | 93 | 95.70 | 85 | 8 | 0 | 0 |
| deleted | 51 | 95.18 | 44 | 7 | 0 | 0 |
| signal | 18 | 71.41 | 0 | 10 | 8 | 0 |
| TM | 21 | 86.06 | 8 | 11 | 2 | 0 |
| tail | 31 | 57.18 | 0 | 4 | 23 | 4 |

Regions use canonical positions: IgV 19–127; C2 133–225; deletion 177–227; signal peptide 1–18; transmembrane segment 239–259; tail 260–290. The complete chain also includes linkers. The database model version is 6, not a claim that an “AlphaFold version 6” predictor was used. This is a precomputed AlphaFold2-derived monomer; exact database-generation seeds/recycles are not supplied by the retrieved entry and were not altered. Local high confidence does not validate a variant fold. Directional PAE block statistics are in results/directional_pae.csv.

### Table S4. Domain-local superpositions

| PDB / label chain | IgV Cα RMSD (Å) | C2 Cα RMSD (Å) |
| --- | --- | --- |
| 3BIK / A | 0.543 | 0.678 |
| 3BIS / B | 0.688 | 0.676 |
| 3FN3 / A | 0.432 | 0.294 |
| 3FN3 / B | 0.628 | 0.689 |
| 4Z18 / A | 0.471 | 0.334 |
| 4Z18 / B | 0.642 | 0.906 |

Reference: 3BIS label chain A. Each fit uses 109 IgV or 93 C2 Cα positions without outlier rejection. These are comparisons of experimental reference structures, not variant-versus-reference fits.

### Figure S1. Wild-type predicted-model confidence

(a) Per-position pLDDT for AlphaFold DB AF-Q9NZQ7-F1, model version 6. Blue/cyan/yellow/orange backgrounds denote >90, >70–90, >50–70 and ≤50 bands, respectively; pale red vertical shading marks canonical positions 177–227. (b) Wild-type predicted aligned error (PAE), in ångströms, on a fixed 0–31.75 Å color scale. Horizontal position identifies the scored residue and vertical position identifies the aligned residue. Grey lines mark selected region boundaries. This is a predicted monomer, not an experimental or variant structure. No membrane-relative arrangement is inferred from high inter-region PAE.

### Independent validation

Direct inter-residue distance calculations reproduced 242 total contacts, 187 contacts involving deleted residues and 121 contacts between retained and deleted residues in 3BIS chain A at 5 Å. Independent checks also covered translation, interface retention, confidence bands and window enumeration.
