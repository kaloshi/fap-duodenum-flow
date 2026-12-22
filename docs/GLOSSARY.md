# Glossary of German names

Documentation, script names, messages, figures and the interactive pages are in English. Column names, categories, sheet names and names of some output files are still German, because the scripts refer to them and the
expected tables of the original analysis use them. They are translated here. The text export of the interactive pages also keeps its original German format, because `QM_02` reads stored exports.

## Names in the thesis

| In this repository | In the thesis based on it |
|---|---|
| MAC panel, `MAC_*` | MYE/LYM panel |
| normal, normal mucosa, Ad0 | non-adenoma (Ad0) |
| adenoma, Adenom, Ad1 | adenoma (Ad1) |
| Trm, CD8 Trm | TRM, CD8 TRM |
| L3 | all lymphocytes |
| `streng CD3−` (columns of `AN_11`, family F5) | alternative CD3⁻ criterion |

Signs in the heat maps: § = marker affected by the staining artefact, values from artefact-free samples only; ‡ = descriptive only (NKp80: unreliable channel, CD39: part of the IE-TRM definition); * = q < 0.05.

## Columns

| German | English |
|---|---|
| probe | sample code `R<run>_<well>` |
| spender | donor (patient) code |
| gewebe: normal, Adenom, Δ Adenom − normal | tissue: normal mucosa, adenoma, difference adenoma − normal |
| ad: Ad0, Ad1 | normal mucosa, adenoma |
| ebene: T, N | level: CD3+, CD3− cells |
| linie, hauptlinie / sublinie / fein | lineage, main lineage / sublineage / fine cluster |
| kennwert, endpunkt, groesse | readout |
| familie | family of tests for the Benjamini-Hochberg correction |
| variante: Hauptanalyse | variant: main analysis |
| Sensitivität: ohne Follikel-Verdacht | sensitivity analysis without follicle-suspect samples |
| n_paare, adenom_hoeher | number of pairs, pairs with a higher value in adenoma |
| ki_unten, ki_oben | lower and upper limit of the confidence interval |
| effekt | effect (Spearman rho or difference of medians, see column test) |
| p, q_bh | p value, Benjamini-Hochberg q value |
| anteil, _pct | fraction, per cent |
| anzahl, n_roh, n_gew | number, raw count, weighted count |
| schwelle | threshold |
| gewicht | weight |
| kofaktor | arcsinh cofactor |
| klasse: Leukozyt, Plasmazelle, tot, Artefakt, Trümmer, Epithel/Parenchym | class: leukocyte, plasma cell, dead, artefact, debris, epithelium/parenchyma |
| verdacht | suspicion |
| komp | compartment (B, Myeloid, T/NK, ...) |
| kleine_probe | sample with fewer than 500 CD45+ cells |
| follikel_verdacht | follicle-suspect (at least 5 % B-like cells of L3) |
| foxp3_artefakt | FOXP3 staining artefact |
| einschluss, grund | included, reason |
| bewertung, hinweis | rating, note |

## Populations

| German | English |
|---|---|
| B-ähnlich | B-like (Lineage+ HLA-DR+ CD3−) |
| CD4 Gedaechtnis | CD4 memory |
| IEL-artige T (CD8dim/CD8-) | IEL-like T cells |
| nicht zuordenbar | unassigned |
| Makrophagen, Monozyt, Granulozyten | macrophages, monocyte, granulocytes |
| Makrophage reif, AF-hoch (Mf3/Mf4 nicht trennbar) | mature macrophage, high AF (Mf3 and Mf4 cannot be separated) |
| monozytennah | close to monocytes |
| B naiv / Gedaechtnis / geswitcht / doppelt negativ | naive / memory / switched / double-negative B cells |
| Eos-Verdacht | suspected eosinophils |
| Vorbehalt, beschreibend | with reservation, descriptive |
| klein HLA-DR+CD39+CD68+ | small HLA-DR+ CD39+ CD68+ events |

## Spigelman parameters

| Key | Meaning |
|---|---|
| P1_summe | Spigelman sum without papilla |
| P2_stadium_III_IV | stage III–IV vs 0–II |
| P3_summe_papille | sum including papilla |
| P4_max_score | highest score |
| P5_anzahl_polypen | number of duodenal polyps |
| P6_groesse_mm | largest polyp (mm) |
| P7_papillenadenom | adenoma of the papilla (yes/no) |

## Files and folders

| German | English |
|---|---|
| gefaerbt / ungefaerbt, ungefaerbt_haelfteB | stained / unstained, unstained half B |
| entmischt | unmixed |
| je_probe, je_spender, je_run | per sample, per donor, per run |
| zuordnung, zellen | assignment, cells |
| Abbildungen, Tabellen | figures, tables |
| _intern | internal: contains donor or sample codes, do not share |
| pruefung, pruefen, abgleich | check, comparison |

## Interactive residual-spillover page

| Button or term | Meaning |
|---|---|
| Quelle, Ziel | source, target |
| Übersicht, Nächstes kritisches | overview, next critical pair |
| Alle Regler | all sliders (expert view) |
| Nulllinie | zero line of the corrected spectrum |
| Gegenspieler, Ausgleich | counterpart marker, compensation |
| Artefakt zeichnen | draw an artefact region |
| Zwischenstand speichern, Stand-Datei laden | save the current state, load a saved state |
| Alles zurück | reset everything |
