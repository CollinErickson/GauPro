I received an email from Brian Ripley on 2026-12-20 to fix the issues on
https://cran.r-project.org/web/checks/check_results_GauPro.html before
2027-01-11.

There was a test failure. I actually fixed it last week.
I was waiting to submit until making some other changes,
but since CRAN is shutting down for two weeks
and I don't want to get delisted, I am submitting this now.

There are a few other minor bug fixes and features also in this change,
but the main reason for this update is to fix the CRAN failure.


## Test environments
* local Windows 11 install, R 4.6.2
* R-hub builder (multiple)
* Ubuntu via GitHub Actions
* Win-builder (devel and release)
* Mac-builder

## R CMD check results

(Note to self: check Rhub with rhub::rhub_check(), then 1,3,5,20,22,30)

* local Windows 11 (12/21/26): 0 errors/warnings/notes

* local Windows 11, _R_CHECK_DEPENDS_ONLY_=TRUE (11/19/25): 0 errors/warnings/notes

* GitHub Actions, Ubuntu (11/19/25): OK

* R-Hub
  intel (11/19/25): OK
  mkl (11/19/25): OK
  linux (R-devel) (11/19/25): OK
  macos (R-devel) (11/19/25): OK
  ubuntu-release (11/19/25): 1 NOTE for slow test
  windows (R-devel) (11/19/25): OK

* Win-Builder, devel (11/19/25): OK

* Win-Builder, release (11/19/25): OK

* macOS builder (11/19/25): OK

## Downstream dependencies

* comparer: This is another one of my packages. I checked it on my
laptop and it was OK. The only code change to this package was a test, so it
shouldn't affect anything else.
