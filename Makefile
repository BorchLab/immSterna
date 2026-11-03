# BorchLab R package. `make green` is the only proof that work is done.
.PHONY: green document test check coverage bioccheck install clean

R := Rscript --vanilla

document:
	$(R) -e 'devtools::document()'

test:
	$(R) -e 'devtools::test(stop_on_failure = TRUE)'

check: document
	$(R) -e 'devtools::check(args = c("--no-manual", "--as-cran"), error_on = "warning")'

bioccheck:
	$(R) -e 'BiocCheck::BiocCheck(".")'

coverage:
	$(R) -e 'covr::report(covr::package_coverage(), file = "coverage.html")'

# FALSE, not "never". Current devtools takes only TRUE, FALSE or NA here
# and aborts on the string, and FALSE has meant "never" in every version
# that accepted either.
install:
	$(R) -e 'devtools::install(upgrade = FALSE)'

clean:
	rm -rf ..Rcheck *.tar.gz coverage.html src/*.o src/*.so

# The single target an agent must run before claiming it is finished.
# It matches what CI runs. Nothing narrower counts.
green: document test check
	@echo "GREEN"

# ---------------------------------------------------------------------------
# Targets deliberately NOT part of `green`.
#
# validate : full-replicate null simulations. Minutes to hours. CI nightly.
#            `make test` runs reduced-replicate versions at a wider band;
#            this runs the real thing. The level of a test statistic is the
#            acceptance criterion for this package, so it gets re-verified
#            on a schedule, not only when someone touches the file.
# fixture  : regenerate the Pyro reference data. Needs Python. Human-run,
#            deliberate, never automatic.
# refreeze : regenerate regression fixtures. Warns loudly first.
# ---------------------------------------------------------------------------
.PHONY: validate fixture refreeze spell lint

validate:
	$(R) -e 'testthat::test_dir("tests/validation", stop_on_failure = TRUE)'

fixture:
	@echo "Regenerating the Pyro reference fixture. This needs a Python venv."
	@echo "See inst/scripts/make_decomptcr_fixture.py"

# refreeze : overwrites the frozen regression fixtures. It REFUSES if a
#            table moved while its `method_version` did not, because a
#            number computed under one form and one computed under another
#            are not comparable and the stamp is how a reader tells. Bump
#            the statistic in R/utils-provenance.R first. The override is
#            IMMSTERNA_REFREEZE_UNBUMPED=yes and it has to be typed.
refreeze:
	@echo "WARNING: this overwrites frozen regression fixtures."
	@echo "Only do this when a statistic changed on purpose, and bump its method_version."
	$(R) -e 'source("data-raw/refreeze.R")'

# spell : the word list, interactively. `tests/spelling.R` runs the same
#         check inside `make green`.
#
#         `error = TRUE` there, because every user-visible change gets a
#         NEWS.md line and a typo in that line is a user-visible defect.
#         `skip_on_cran`, because a hunspell dictionary that differs
#         between a build machine and this one is not a defect in this
#         package and must not fail somebody else's build. So it runs
#         here and in CI and skips on the CRAN and Bioconductor builders.
#
#         `tests/spelling.R` is one expression with no comments in it,
#         and has to stay that way. `spelling` generates the
#         `spelling.Rout.save` that `R CMD check` diffs the run against,
#         and it builds the expected output by joining that file's lines
#         with a continuation prompt. A top-level comment echoes with a
#         `>` rather than a `+`, so any comment in there turns into a
#         check NOTE about output that does not match.
spell:
	$(R) -e 'spelling::spell_check_package()'

lint:
	$(R) -e 'lintr::lint_package()'
