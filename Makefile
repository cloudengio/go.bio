.PHONY: build test pr regression-env regression regression-image

SUBMODULES = $(wildcard */)

build:
	multimod build

test:
	multimod test

lint:
	multimod lint

deps:
	multimod update
	go work sync
	multimod tidy

pr:
	go install cloudeng.io/go/cmd/goannotate@latest \
		cloudeng.io/go/cmd/gousage@latest \
		cloudeng.io/go/cmd/gomarkdown@latest
	go install golang.org/x/tools/cmd/goimports@latest
	multimod --config=.multimod.yaml usage annotate markdown

all:
	multimod update
	multimod build
	multimod test
	multimod lint
	multimod --config=.multimod.yaml markdown

# Regression tests against reference bioinformatics tools; see
# regression/doc.go. regression-env creates the conda environment of tools
# (once), and regression runs the tests against it, failing if any tool is
# missing or not at its pinned version.
REGRESSION_PREFIX ?= $(CURDIR)/.bio-regression

regression-env:
	mamba env create --yes --prefix $(REGRESSION_PREFIX) --file regression/environment.yml
	regression/fix-env.sh $(REGRESSION_PREFIX)

regression:
	BIO_REGRESSION_PREFIX=$(REGRESSION_PREFIX) \
		go test -count=1 ./regression/...

regression-image:
	docker build -f regression/Dockerfile -t bio-regression .
