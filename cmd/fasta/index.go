// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"context"
	"errors"
	"fmt"
	"io"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/bio/formats/fasta"
	"cloudeng.io/bio/formats/fasta/index"
	"cloudeng.io/cmdutil/flags"
)

type indexModeFlag index.Mode

func (indexModeFlag) EnumValues() map[string]indexModeFlag {
	m := map[string]indexModeFlag{}
	for _, mode := range index.Modes() {
		m[mode.String()] = indexModeFlag(mode)
	}
	return m
}

type indexFlags struct {
	Mode         flags.Enum[indexModeFlag] `subcmd:"mode,fm,'indexing algorithm: fm (FM-index), kmer (Binary Fuse + ntHash), or id (ID index only)'"`
	KmerSize     int                       `subcmd:"k,31,k-mer length when --mode=kmer"`
	SASampleRate int                       `subcmd:"sa-sample-rate,32,'suffix array sample rate for locate in fm mode (0 to disable, or power of 2)'"`
	Alphabet     flags.Enum[alphabetFlag]  `subcmd:"alphabet,any,'sequence alphabet validation: any, dna, rna, or protein'"`
	PreserveCase bool                      `subcmd:"preserve-case,false,preserve sequence case instead of uppercasing"`
	Output       string                    `subcmd:"output,,output index file path (defaults to <file>.fidx)"`
}

type indexCommand struct {
	in  io.Reader
	out io.Writer
}

func (c *indexCommand) run(ctx context.Context, values any, args []string) error {
	iv := values.(*indexFlags)
	inPath := cliutil.InputPath(args)
	outPath := iv.Output
	if outPath == "" {
		if inPath == "" {
			return errors.New("--output is required when indexing stdin")
		}
		outPath = inPath + ".fidx"
	}

	opts := []index.Option{
		index.WithMode(index.Mode(iv.Mode.Value)),
		index.WithKmerSize(iv.KmerSize),
		index.WithSASampleRate(iv.SASampleRate),
		index.WithAlphabet(fasta.Alphabet(iv.Alphabet.Value)),
		index.WithUppercase(!iv.PreserveCase),
	}

	var idx *index.T
	if err := cliutil.WithIO(c.in, c.out, args, outPath, func(in io.Reader, out io.Writer) error {
		var err error
		idx, err = index.Build(ctx, in, opts...)
		if err != nil {
			return err
		}
		_, err = idx.WriteTo(out)
		return err
	}); err != nil {
		return err
	}
	if !cliutil.IsStdio(outPath) {
		_, err := fmt.Fprintf(c.out, "indexed %d sequences (%d bases) mode=%s -> %s\n",
			idx.NumSeqs(), idx.TotalBases(), idx.Mode(), outPath)
		return err
	}
	return nil
}
