# [cloudeng.io/bio/cmd/delta](https://pkg.go.dev/cloudeng.io/bio/cmd/delta?tab=doc)


panic: field Threads: failed to parse tag: threads,0,number of parallel
reader/hasher workers (defaults to min(CPU count, 16))

goroutine 1 [running]:
cloudeng.io/cmdutil/subcmd.(*CurrentCommand).MustRunner(0x10?, 0x102dfed78?,
{0x102dc2ac8?, 0x65698684ee80?})

    /Users/cnicolaou/LocalOnly/dev/github.com/cloudengio/go.pkgs/cmdutil/subcmd/yaml.go:146 +0x80

main.createCLIWithExit({0x102e307d8, 0x656986782018}, {0x102e30778,
0x656986782020}, {0x102e30778, 0x656986782028}, 0x102e321c0)

    /Users/cnicolaou/LocalOnly/dev/github.com/cloudengio/go.bio/cmd/delta/cli.go:74 +0x5c4

main.createCLI({0x102e307d8?, 0x656986782018?}, {0x102e30778?,
0x656986782020?}, {0x102e30778?, 0x656986782028?})

    /Users/cnicolaou/LocalOnly/dev/github.com/cloudengio/go.bio/cmd/delta/cli.go:53 +0x3c

cloudeng.io/bio/cmd/internal/cliutil.Main({0x102bc3670, 0x5}, 0x102e321b8)

    /Users/cnicolaou/LocalOnly/dev/github.com/cloudengio/go.bio/cmd/internal/cliutil/cliutil.go:36 +0xe0

main.main()

    /Users/cnicolaou/LocalOnly/dev/github.com/cloudengio/go.bio/cmd/delta/main.go:12 +0x30

Command `delta` provides subcommands to filter, convert to PAF, compute
pairwise ANI, and summarize MUMmer .`delta` alignment files.


