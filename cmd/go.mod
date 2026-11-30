module cloudeng.io/bio/cmd

go 1.27.4

require (
	cloudeng.io/algo v0.0.0-20261128182720-0bd27e24c402
	cloudeng.io/bio/formats v0.0.0-00010101000000-000000000000
	cloudeng.io/cmdutil v0.0.0-20261128182720-0bd27e24c402
)

require (
	cloudeng.io/errors v0.0.14-0.20260312171538-61fcde6ce278 // indirect
	cloudeng.io/file v0.0.0-20261026191912-bcd1dece5d6c // indirect
	cloudeng.io/logging v0.0.0-20261123235553-076c9b54dc11 // indirect
	cloudeng.io/sync v0.0.12-0.20260804222138-e9281ed260ba // indirect
	cloudeng.io/sys v0.0.0-20261123235553-076c9b54dc11 // indirect
	cloudeng.io/text v0.0.16-0.20260624171915-da98fe9dec2b // indirect
	cloudeng.io/types v0.0.0-20261123235553-076c9b54dc11 // indirect
	golang.org/x/sys v0.50.0 // indirect
	gopkg.in/yaml.v3 v3.0.1 // indirect
)

// TODO: replace with a pseudo-version of cloudeng.io/bio/formats once
// formats/paf has been merged to main.
replace cloudeng.io/bio/formats => ../formats
