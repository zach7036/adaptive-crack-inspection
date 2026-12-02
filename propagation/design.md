# Larger-width confirmation design

The primary endpoint is agreement between the population median bits of the first connected 16-edge crack and global failure voltage. Use widths 80, 96 and 128, with 800, 800 and 400 specimens, respectively, IDs starting at zero at each width and independent NumPy streams keyed by 7419206, width and ID. The timing pilot used ID 999999, outside all study samples. Complete each fixed sample regardless of interim outcomes. Use the full-cohort median rank estimator and simultaneous two-sided 95% intervals over the three widths, accounting for uncertainty in both population medians. The uniform positive-margin transfer target is 60%. Report terminal avalanche frequency and the median specimen-wise ratio of initiation to failure voltage as descriptive secondary quantities.

Widths and counts were chosen for compute cost and fixed before generating study trajectories. This is a project record, not an externally registered protocol.

## Paired intervention experiment

Separately, use widths 32 and 64 and 600 independent pairs per width. Tile each row's vertical fuses with disjoint four-edge runs. Choose the run-strength threshold so that exactly half the population of specimens has any all-weak run. Couple a specimen with zero weak runs to a specimen with at least one. Use three sizes for the region resampled around a planted run: just the run, its aligned 8-by-8 tile, or its aligned 16-by-16 tile. All three use the same background and the same weak-run locations. Measure global median-bit disagreement, using a common calibration median per width. Use 95% simultaneous intervals for the six disagreement probabilities including uncertainty in the two global medians. Keep the two experiment families separate.

## Fresh follow-up at width 128

After completing the initial 400 specimens at width 128 (59.5% empirical agreement), fix a separate study of 1,600 specimens at that width, with IDs 20000–21599 and the same size-16 target. Estimate agreement from the full ranks in the fresh cohort. Use a standalone two-sided 95% interval with 0.025 error allocated to the two median bands and 0.025 to the binomial interval. Use none of the initial 400 in this estimate or interval. No early stopping.

## Conditional replica follow-up

After seeing the initial independent paired flip rates, fix the four-bond run intervention and condition on the entire specimen outside its flagged runs and on their locations. Use eight independent conditional completions per arm on each fresh exterior. Fix 600 exteriors at width 32 and 1,000 at width 64. Use seed namespace 2951806, outside the earlier studies. Estimate the largest flip probability attainable by any coupling of the two arms conditional on that exterior. Use simultaneous 95% confidence across these two widths for the finite-replica bounds, including global cutoff uncertainty. This experiment investigates a preselected coupling family, not arbitrary changes to a crack or every possible inspection algorithm.
