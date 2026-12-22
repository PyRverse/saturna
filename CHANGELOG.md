# Changelog

## 0.1.0rc2

Packaging metadata, platform tests and a self-contained README example.
No statistical code changed. See [docs/release-0.1.0rc2.md](docs/release-0.1.0rc2.md).

## 0.1.0rc1 (not published, 2026-12-17)

Release candidate for independent bulk transcript usage: quasi-binomial fits,
nonrobust limma moderation, moderated tests, BH and empirical calibration.
No tag or package has been published. Evidence and sign-off are in
[docs/release-0.1.0rc1.md](docs/release-0.1.0rc1.md).

### Added
- Pasilla real-data benchmark against satuRn 1.20.0, with the original
  criterion and the post hoc regression gate reported separately (#2, PR #1).
- Frozen GSE172421 protocol (#3, PR #9) and its run against satuRn (#4, PR #16).
  The protocol comparison fails and is documented as a known limitation.
- Controlled empirical-null mixture study, opt-in simulation command and
  deterministic tests for degeneracy, extreme tails and the 499/500 switch
  (#5, PRs #11 and #14). BH trace diagnostic for #10 (PR #12).
- Installed wheel and source distribution checks outside the checkout, on
  Python 3.11, 3.13 and minimum dependencies (#6, PR #8). The source archive
  excludes the two compressed GSE172421 reference tables.
- Known limitations in docs/support.md for #10 (PR #13) and GSE172421 (PR #16).
- Release notes, this changelog and an out-of-scope list in docs/support.md.

- GTEx v8 studies for empirical BH coverage (#15): artery screen (PR #19,
  stopped), skin comparison (PR #21, no coverage) and an ordered protocol
  (PR #24) whose heart contrast covers both sides of 0.05. All calls match
  satuRn there. The empirical numerical budgets fail and are retained.

### Changed
- Version 0.1.0a1 to 0.1.0rc1 in pyproject.toml and saturna.__version__.
- Transcript rows are grouped by gene once per fit (PR #1). Output and row
  order are unchanged.

### Not changed
- Runtime statistics code was not changed to remove any documented
  discrepancy. All original failing criteria and archived reports are kept.

## 0.1.0a1

First alpha: synthetic numerical parity with genuine R fixtures (51
comparisons), support matrix, provenance and license notices.
