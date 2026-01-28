# scTrends 0.2.0

## Major Changes

### New Trend Strength Calculation
- **Implemented typicality-based strength scoring**: Measures how well each gene exemplifies its assigned trend pattern
  - `Stable`: strength based on flatness, `exp(-5*CV)`
  - `Up/Down`: strength based on steepness and monotonicity, `sqrt(change_score * mono_score)`
  - `Up-Down/Down-Up`: strength based on peak prominence
  - `Complex`: strength based on oscillation frequency
- Strength is now **independent of user-defined classification thresholds**
- Uses saturating functions (e.g., `x/(x+0.3)`) with theoretical basis in signal processing
- **Interpretation**: `strength = 1.0` indicates a near-perfect exemplar of the pattern

### Improved P-value Calculation
- **Changed to omnibus test**: Tests for the existence of *any* temporal signal (not specific trend types)
- Method: Permutation-based deviance reduction test comparing GAM model vs. null model
- **Important**: P-values test "is there temporal structure?" rather than "does this belong to category X?"
- More statistically rigorous and interpretable

## Breaking Changes
- `trend_strength` values have changed and are **not comparable to v0.1.0**
- If you used previous strength scores for filtering, please re-run your analysis

## Bug Fixes
- Fixed issue where some genes had `trend_strength = 0`
- Improved handling of edge cases in borderline classifications

## Documentation
- Enhanced documentation with detailed formula explanations
- Added strength interpretation guidelines
- Clarified the meaning and usage of p-values

---

# scTrends 0.1.0

- Initial release