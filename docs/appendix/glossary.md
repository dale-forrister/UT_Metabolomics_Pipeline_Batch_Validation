# Scores

What each score in [README section 2](../../README.md#2-how-every-sweep-is-scored) calculates,
described from the code that computes it.

## Found

### Main-ion recovery

The share of injections where a standard's main ion is really there that also have a value for
it in the feature table, averaged over the 21 standards. Computed by `scripts/ion_coverage.R`
in three steps.

1. **Is the ion in the raw data?** For every own-cocktail injection, `build_expected_features.R`
   extracts the ion's EIC from the mzML file (15 ppm / 0.003 Da) and looks within 0.1 min of
   the standard's own apex in that injection. The ion is present if the highest point there is
   at least 5×10⁴ and is a real apex, not the edge of the window. This is done without mzmine.
2. **Which row is the ion's?** In mzmine's feature table, the rows within 5 ppm (at least
   0.001 Da) and 0.5 min of the ion's expected RT; if several, the one detected in the most
   own-cocktail injections. A standard with no such row scores 0.
3. **Does the row have a value?** Only the injections where the ion is present are counted.
   *Before gap filling*: the value is DETECTED. *After gap filling*: the value is DETECTED, or
   gap-filled (ESTIMATED) with an area above the row's background, the 95th percentile of the
   row's areas in the other cocktail.

Recovery per standard = injections with a value ÷ injections where the ion is present, over all
five concentrations.

### Standards found

The number of the 21 standards whose main-ion recovery is at least 50%.

### Standards kept at each concentration

The same as standards found, within one concentration (C1 to C5). A standard is only counted at a
concentration if its main ion is present in the raw data in at least 5 of that concentration's
injections; at C5 that leaves 18 of the 21 (citric, gallic and salicylic acid are present in only
1–3). Computed by `scripts/noise_sweep_summary.R`.

### Standards with a usable response curve

The number of standards kept (after gap filling) at 4 or more of the 5 concentrations.
`scripts/curve_readiness.R` also reports 5 and ≥ 3 points, and checks that the median area
falls from each usable concentration to the next lower one.

### Expected ions found

The same calculation as main-ion recovery, for each standard's 63 other ions in the truth list
([M+H]+ when it is not the main ion, other adducts, multimers, water losses). An ion is found at
≥ 50% recovery; an ion never present in the raw data counts as not found. Also reported by ion
type. `scripts/ion_coverage.R`.

### Gap-filled values the right size

For each gap-filled value on a standard's main-ion row, `scripts/score_gapfill_dups.R` divides
mzmine's height by the height of the standard's apex in that injection's raw EIC. A ratio of
0.5–2 is the right size; below 0.5 usually means gap filling integrated a slice of a peak that
had drifted (L-tryptophan). The score is the share of gap-filled values above background in the
right range.

## Clean

All Clean scores come from `scripts/score_mzmine_sweeps.R`. For each standard and each of its
injections, the script takes every DETECTED peak at the main ion's m/z (15 ppm / 0.003 Da) and
measures its RT relative to the standard's own apex in that injection, so drift cancels out.
Each peak is assigned to the nearest expected feature (the standard itself, or one of its
secondary peaks: a different compound at the same m/z, a fixed distance away) if it is within
0.1 min of it.

### Peak errors

Merged + mixed, summed over all standards and injections. Both are errors that can't be undone
after export.

### Merged

Injections where an expected feature has no peak of its own, but its expected RT falls inside the
RT range of the peak assigned to a neighbouring expected feature: the resolver didn't cut
between them.

### Mixed

Each row is labelled with the expected feature most of its peaks belong to. A peak of one
feature that sits on a row labelled with another counts as mixed: the aligner put two compounds
on the same row.

### Split over rows

The number of expected features with less than 95% of their peaks on a single row: one compound
spread over two or more rows, usually by drift. The rows can be summed after export, so this is
not counted as an error.

### Secondary peaks kept separate

The number of the 16 secondary peaks detected as their own peak in at least 50% of the
injections where the raw data have them.

### Coumaric acids mixed

Mixed peaks between p-coumaric and 3-coumaric acid, which have the same m/z and elute 0.23 min
apart. Should be 0.

## Grouped

All Grouped scores come from `scripts/score_grouping.R`. Correlation groups are rebuilt from
mzmine's exported correlation edges ("MS1 shape correlation"): rows connected directly or
through other rows form one group. Each truth-list ion is matched to a row at its m/z (5 ppm /
0.001 Da) within 0.1 min of its expected RT.

### Expected ions in the standard's group

Of the 63 expected ions, the number whose row is in the same correlation group as the standard's
main-ion row. Always out of 63: an ion with no row counts as not in the group.

### Not linked although both rows exist

Expected ions whose row and the main-ion row both exist but are in different groups. The script
records the first check the pair fails: apexes further apart than mzmine's RT tolerance
(median over injections where both are detected), detected together in too few injections,
heights not correlated across injections, or otherwise (by elimination) peak shape.

### No row

Expected ions with no row at all, so there was nothing to link: a detection problem, not a
grouping one.

### Standards merged

The number of standards whose correlation group also holds another standard's ion. Should be 0.

### Unexplained members

Rows in a standard's group that are not one of its truth-list ions. Each is checked by m/z
against the standard's other possible ions (the comprehensive positive ion list plus water
losses), their 13C isotopes, and the other standards' ions; those that match nothing are
unexplained. Reported as rows and as their share of the group's signal (summed height over the
standard's cocktail).

## Cost

### Features

The number of rows in the final feature table.

### Signal in the standards' groups

For each cocktail, the summed peak height of every row over that cocktail's injections; the
score is the share in the correlation groups of that cocktail's standards.
`scripts/score_grouping.R` (heights); `scripts/signal_budget.R` gives the same split by area,
also for the part of the run before the column wash (≤ 11.5 min).

### Group signal explained by known ions

Within the standards' groups, the share of signal in the main ions, their expected ions, other
known adducts and 13C isotopes, and known neutral losses from [M+H]+ (H2O, NH3, CO, CO2,
HCOOH, CH3OH). The rest is unexplained. `scripts/signal_budget.R`.

### Singletons

The share of features detected (not gap-filled) in only one injection of their stronger
cocktail (out of 100). `scripts/singletons.R`.

### Main ion in the wrong cocktail

For each standard, the share of the other cocktail's injections with a detected peak at its main
ion's m/z (10 ppm) near its expected RT (within 0.5 min), averaged over the standards. These are
injections that don't contain the standard: noise, carryover, or another compound at the same
mass. `scripts/score_mzmine_sweeps.R`.

### Rows mostly gap-filled

Rows detected in 5 or fewer cocktail injections but with a value (detected or gap-filled) in 20
or more: rows whose values come almost entirely from gap filling. `scripts/score_gapfill_dups.R`.

### Run time

Minutes for the whole batch (205 injections), from mzmine's log. Only comparable between runs
made one after another on an idle machine.
