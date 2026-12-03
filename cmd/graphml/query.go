// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"bufio"
	"context"
	"errors"
	"fmt"
	"io"
	"sort"
	"strings"

	"cloudeng.io/bio/cmd/internal/cliutil"
	fastaindex "cloudeng.io/bio/formats/fasta/index"
	"cloudeng.io/bio/formats/graphml"
	graphmlidx "cloudeng.io/bio/formats/graphml/index"
	"cloudeng.io/cmdutil/boolexpr"
	"cloudeng.io/cmdutil/flags"
)

type clusterSort string

const (
	sortName     clusterSort = "name"
	sortMembers  clusterSort = "members"
	sortMinBP    clusterSort = "min-bp"
	sortMedianBP clusterSort = "median-bp"
	sortMaxBP    clusterSort = "max-bp"
	sortTotalBP  clusterSort = "total-bp"
	sortN50      clusterSort = "n50"
	sortSpan     clusterSort = "span"
	sortRatio    clusterSort = "ratio"
)

var clusterSortValues = map[string]clusterSort{
	string(sortName):     sortName,
	string(sortMembers):  sortMembers,
	string(sortMinBP):    sortMinBP,
	string(sortMedianBP): sortMedianBP,
	string(sortMaxBP):    sortMaxBP,
	string(sortTotalBP):  sortTotalBP,
	string(sortN50):      sortN50,
	string(sortSpan):     sortSpan,
	string(sortRatio):    sortRatio,
}

func (clusterSort) EnumValues() map[string]clusterSort {
	return clusterSortValues
}

type clustersFlags struct {
	ClusterFlags
	Contig     flags.Repeating          `subcmd:"contig,,show clusters containing the named contig/item (repeatable)"`
	Item       flags.Repeating          `subcmd:"item,,alias for --contig (repeatable)"`
	Expr       string                   `subcmd:"expr,,optional node boolean filter expression"`
	Type       string                   `subcmd:"type,,filter by cluster_type attribute"`
	MinSize    int                      `subcmd:"min-size,0,minimum cluster member count"`
	MaxSize    int                      `subcmd:"max-size,0,'maximum cluster member count (0 for unlimited)'"`
	FASTAIndex string                   `subcmd:"fasta-index,,optional FASTA index (.fidx) to compute per-cluster contig length distributions"`
	Sort       flags.Enum[clusterSort]  `subcmd:"sort,name,'sort order: name, members, min-bp, median-bp, max-bp, total-bp, n50, span, or ratio'"`
	Summary    bool                     `subcmd:"summary,false,include aggregate within-cluster contig size summary in text mode (with --fasta-index)"`
	Count      bool                     `subcmd:"count,false,print only the total count of matching clusters"`
	Format     flags.Enum[outputFormat] `subcmd:"format,text,'output format: text, tsv, or json'"`
	Output     string                   `subcmd:"output,,output file path (defaults to stdout)"`
}

type clustersCommand struct {
	in  io.Reader
	out io.Writer
}

type clusterQueryHit struct {
	Item    string                    `json:"item,omitempty"`
	Cluster graphmlidx.ClusterSummary `json:"cluster"`
	Lengths *graphmlidx.LengthSummary `json:"lengths,omitempty"`
}

func parseClustersFlags(cf *clustersFlags) (boolexpr.T, error) {
	if cf.MinSize < 0 || cf.MaxSize < 0 {
		return boolexpr.T{}, errors.New("--min-size and --max-size must be >= 0")
	}
	if cf.Sort.Value != sortName && cf.Sort.Value != sortMembers && cf.FASTAIndex == "" {
		return boolexpr.T{}, fmt.Errorf("--sort=%s requires --fasta-index", cf.Sort.Value)
	}
	if cf.Expr == "" {
		return boolexpr.T{}, nil
	}
	return graphml.ParseFilter(cf.Expr)
}

func (c *clustersCommand) run(ctx context.Context, values any, args []string) error {
	cf := values.(*clustersFlags)
	expr, err := parseClustersFlags(cf)
	if err != nil {
		return err
	}
	idx, err := openGraphIndex(ctx, c.in, args[0], cf.ClusterFlags, false)
	if err != nil {
		return err
	}
	fidx, err := openOptionalFASTAIndex(cf.FASTAIndex)
	if err != nil {
		return err
	}
	out, commit, err := openCommandOutput(c.out, cf.Output)
	if err != nil {
		return err
	}

	items := make([]string, 0, len(cf.Contig.Values)+len(cf.Item.Values))
	items = append(items, cf.Contig.Values...)
	items = append(items, cf.Item.Values...)

	matches := collectMatchingClusters(idx, items, cf, expr)
	if cf.Count {
		_, err := fmt.Fprintf(out, "%d\n", len(matches))
		return commit(err)
	}
	return commit(renderClusterHits(out, idx, fidx, matches, cf, len(items) > 0))
}

func renderClusterHits(out io.Writer, idx *graphmlidx.T, fidx *fastaindex.T, matches []clusterQueryHit, cf *clustersFlags, withItem bool) error {
	if fidx != nil {
		attachClusterLengths(idx, fidx, matches)
	}
	sortClusterHits(matches, cf.Sort.Value)
	if cf.Summary && fidx != nil && cf.Format.Value == formatText {
		if err := writeClustersSpreadSummary(out, matches); err != nil {
			return err
		}
	}
	return writeClusterHits(out, matches, withItem, fidx != nil, cf.Format.Value)
}

func attachClusterLengths(idx *graphmlidx.T, fidx *fastaindex.T, hits []clusterQueryHit) {
	if len(hits) == 0 {
		return
	}
	byName := make(map[string]graphmlidx.LengthSummary, idx.NumClusters())
	for _, cl := range idx.ClusterLengths(fidx) {
		byName[cl.Name] = cl.Lengths
	}
	for i := range hits {
		if ls, ok := byName[hits[i].Cluster.Name]; ok {
			copyLS := ls
			hits[i].Lengths = &copyLS
		}
	}
}

func sortClusterHits(hits []clusterQueryHit, by clusterSort) {
	if by == sortName || len(hits) < 2 {
		return
	}
	sort.Slice(hits, func(i, j int) bool {
		ki, kj := clusterSortKey(hits[i], by), clusterSortKey(hits[j], by)
		if ki != kj {
			return ki > kj
		}
		return hits[i].Cluster.Name < hits[j].Cluster.Name
	})
}

func clusterSortKey(h clusterQueryHit, by clusterSort) float64 {
	if by == sortMembers {
		return float64(h.Cluster.MemberCount)
	}
	if h.Lengths == nil {
		return 0
	}
	switch by {
	case sortMinBP:
		return float64(h.Lengths.MinLength)
	case sortMedianBP:
		return float64(h.Lengths.MedianLength)
	case sortMaxBP:
		return float64(h.Lengths.MaxLength)
	case sortTotalBP:
		return float64(h.Lengths.TotalBases)
	case sortN50:
		return float64(h.Lengths.N50)
	case sortSpan:
		return float64(h.Lengths.Span)
	case sortRatio:
		return h.Lengths.Ratio
	default:
		return 0
	}
}

func writeClustersSpreadSummary(out io.Writer, hits []clusterQueryHit) error {
	perCluster := make([]graphml.LengthSummary, 0, len(hits))
	for _, h := range hits {
		if h.Lengths != nil {
			perCluster = append(perCluster, *h.Lengths)
		}
	}
	sp := graphml.SummarizeClusterSpread(perCluster)
	if sp == nil {
		return nil
	}
	_, err := fmt.Fprintf(out, "within_cluster_spread: clusters=%d variable=%d span=[min=%d median=%d max=%d mean=%.1f] ratio=[min=%.2f median=%.2f max=%.2f mean=%.2f]\n",
		sp.MeasuredClusters, sp.VariableClusters, sp.MinSpan, sp.MedianSpan, sp.MaxSpan, sp.MeanSpan,
		sp.MinRatio, sp.MedianRatio, sp.MaxRatio, sp.MeanRatio)
	return err
}

func collectMatchingClusters(idx *graphmlidx.T, items []string, cf *clustersFlags, expr boolexpr.T) []clusterQueryHit {
	keep := func(cs graphmlidx.ClusterSummary) bool {
		if cs.MemberCount < cf.MinSize {
			return false
		}
		if cf.MaxSize > 0 && cs.MemberCount > cf.MaxSize {
			return false
		}
		if cf.Type != "" && attrVal(cs.NodeAttrs, "cluster_type") != cf.Type {
			return false
		}
		if !expr.IsEmpty() {
			rec := graphml.Record{
				Kind: graphml.KindNode,
				Node: graphml.Node{ID: firstOrEmpty(cs.NodeIDs), Attrs: cs.NodeAttrs},
			}
			if !expr.Eval(&rec) {
				return false
			}
		}
		return true
	}

	var out []clusterQueryHit
	if len(items) > 0 {
		for _, item := range items {
			csList, ok := idx.ItemClusters(item)
			if !ok {
				continue
			}
			for _, cs := range csList {
				if keep(cs) {
					out = append(out, clusterQueryHit{Item: item, Cluster: cs})
				}
			}
		}
		return out
	}
	for cs := range idx.Clusters() {
		if keep(cs) {
			out = append(out, clusterQueryHit{Cluster: cs})
		}
	}
	return out
}

func writeClusterHits(out io.Writer, hits []clusterQueryHit, withItem, withLengths bool, format outputFormat) error {
	if format == formatJSON {
		if withItem || withLengths {
			return cliutil.WriteJSON(out, hits)
		}
		summaries := make([]graphmlidx.ClusterSummary, len(hits))
		for i, h := range hits {
			summaries[i] = h.Cluster
		}
		return cliutil.WriteJSON(out, summaries)
	}
	for _, h := range hits {
		if err := writeClusterHitLine(out, h, withItem, format); err != nil {
			return err
		}
	}
	return nil
}

func writeClusterHitLine(out io.Writer, h clusterQueryHit, withItem bool, format outputFormat) error {
	ctype := attrVal(h.Cluster.NodeAttrs, "cluster_type")
	rep := attrVal(h.Cluster.NodeAttrs, "representative_contig")
	if format == formatTSV {
		return writeClusterHitTSV(out, h, withItem, ctype, rep)
	}
	var sb strings.Builder
	if withItem {
		fmt.Fprintf(&sb, "item=%s\t", h.Item)
	}
	fmt.Fprintf(&sb, "cluster=%s\tmembers=%d", h.Cluster.Name, h.Cluster.MemberCount)
	if ctype != "" {
		fmt.Fprintf(&sb, "\ttype=%s", ctype)
	}
	if rep != "" {
		fmt.Fprintf(&sb, "\trep=%s", rep)
	}
	if l := h.Lengths; l != nil && l.FoundInFASTA > 0 {
		fmt.Fprintf(&sb, "\tmin_bp=%d\tmedian_bp=%d\tmax_bp=%d\tn50=%d\ttotal_bp=%d\tratio=%.2f",
			l.MinLength, l.MedianLength, l.MaxLength, l.N50, l.TotalBases, l.Ratio)
	}
	sb.WriteByte('\n')
	_, err := io.WriteString(out, sb.String())
	return err
}

func writeClusterHitTSV(out io.Writer, h clusterQueryHit, withItem bool, ctype, rep string) error {
	var sb strings.Builder
	if withItem {
		sb.WriteString(h.Item)
		sb.WriteByte('\t')
	}
	fmt.Fprintf(&sb, "%s\t%d\t%s\t%s", h.Cluster.Name, h.Cluster.MemberCount, ctype, rep)
	if l := h.Lengths; l != nil {
		fmt.Fprintf(&sb, "\t%d\t%d\t%d\t%d\t%d\t%d\t%.2f",
			l.FoundInFASTA, l.MinLength, l.MedianLength, l.MaxLength, l.N50, l.TotalBases, l.Ratio)
	}
	sb.WriteByte('\n')
	_, err := io.WriteString(out, sb.String())
	return err
}

type membersFlags struct {
	ClusterFlags
	Cluster          flags.Repeating          `subcmd:"cluster,,cluster ID or name to inspect (repeatable)"`
	FASTAIndex       string                   `subcmd:"fasta-index,,optional FASTA index (.fidx) to annotate member lengths and descriptions"`
	OnlyInFASTA      bool                     `subcmd:"only-in-fasta,false,emit only members found in --fasta-index"`
	OnlyMissingFASTA bool                     `subcmd:"only-missing-fasta,false,emit only members absent from --fasta-index"`
	Summary          bool                     `subcmd:"summary,false,include FASTA sequence length summary (min/p25/median/p75/max/N50/ratio)"`
	Histogram        bool                     `subcmd:"histogram,false,include FASTA contig length bin counts (requires --fasta-index)"`
	Format           flags.Enum[outputFormat] `subcmd:"format,text,'output format: text, tsv, or json'"`
	Output           string                   `subcmd:"output,,output file path (defaults to stdout)"`
}

type membersCommand struct {
	in  io.Reader
	out io.Writer
}

func (c *membersCommand) run(ctx context.Context, values any, args []string) error {
	mf := values.(*membersFlags)
	if (mf.OnlyInFASTA || mf.OnlyMissingFASTA || mf.Histogram) && mf.FASTAIndex == "" {
		return errors.New("--only-in-fasta, --only-missing-fasta, and --histogram require --fasta-index")
	}
	if mf.OnlyInFASTA && mf.OnlyMissingFASTA {
		return errors.New("--only-in-fasta and --only-missing-fasta cannot both be set")
	}
	clusters := make([]string, 0, len(mf.Cluster.Values)+len(args)-1)
	clusters = append(clusters, mf.Cluster.Values...)
	clusters = append(clusters, args[1:]...)
	if len(clusters) == 0 {
		return errors.New("specify at least one cluster via positional argument or --cluster")
	}

	idx, err := openGraphIndex(ctx, c.in, args[0], mf.ClusterFlags, false)
	if err != nil {
		return err
	}
	fidx, err := openOptionalFASTAIndex(mf.FASTAIndex)
	if err != nil {
		return err
	}

	resolved := make([]graphmlidx.ResolvedCluster, 0, len(clusters))
	for _, cname := range clusters {
		rc, ok := idx.ResolveClusterMembers(cname, fidx)
		if !ok {
			return fmt.Errorf("cluster %q not found", cname)
		}
		rc.Members = filterMembersByFASTA(rc.Members, mf.OnlyInFASTA, mf.OnlyMissingFASTA)
		resolved = append(resolved, rc)
	}

	out, commit, err := openCommandOutput(c.out, mf.Output)
	if err != nil {
		return err
	}
	return commit(writeResolvedClusters(out, resolved, fidx != nil, mf.Summary, mf.Histogram, mf.Format.Value))
}

func filterMembersByFASTA(members []graphmlidx.ResolvedItem, onlyIn, onlyMissing bool) []graphmlidx.ResolvedItem {
	if !onlyIn && !onlyMissing {
		return members
	}
	out := make([]graphmlidx.ResolvedItem, 0, len(members))
	for _, m := range members {
		if onlyIn && m.InFASTA {
			out = append(out, m)
		} else if onlyMissing && !m.InFASTA {
			out = append(out, m)
		}
	}
	return out
}

func writeResolvedClusters(out io.Writer, clusters []graphmlidx.ResolvedCluster, hasFASTA, showSummary, showHist bool, format outputFormat) error {
	if format == formatJSON {
		return cliutil.WriteJSON(out, clusters)
	}
	for _, rc := range clusters {
		if format == formatText {
			if err := writeClusterMemberHeader(out, rc, hasFASTA, showSummary, showHist); err != nil {
				return err
			}
		}
		for _, m := range rc.Members {
			if err := writeMemberLine(out, rc.Name, m, hasFASTA, format); err != nil {
				return err
			}
		}
	}
	return nil
}

func writeClusterMemberHeader(out io.Writer, rc graphmlidx.ResolvedCluster, hasFASTA, showSummary, showHist bool) error {
	if _, err := fmt.Fprintf(out, "cluster %s (%d members)", rc.Name, rc.MemberCount); err != nil {
		return err
	}
	if hasFASTA && showSummary {
		l := rc.Lengths
		if _, err := fmt.Fprintf(out, "  fasta_found=%d missing=%d total_bp=%d min=%d p25=%d median=%d p75=%d p90=%d max=%d mean=%.1f n50=%d span=%d ratio=%.2f",
			l.FoundInFASTA, l.MissingFromFASTA, l.TotalBases, l.MinLength, l.P25Length, l.MedianLength, l.P75Length, l.P90Length, l.MaxLength, l.MeanLength, l.N50, l.Span, l.Ratio); err != nil {
			return err
		}
	}
	if _, err := io.WriteString(out, "\n"); err != nil {
		return err
	}
	if hasFASTA && showHist && len(rc.Lengths.Histogram) > 0 {
		if _, err := io.WriteString(out, "  length_bins:"); err != nil {
			return err
		}
		for _, b := range rc.Lengths.Histogram {
			if _, err := fmt.Fprintf(out, " %s=%d", b.Label, b.Count); err != nil {
				return err
			}
		}
		if _, err := io.WriteString(out, "\n"); err != nil {
			return err
		}
	}
	return nil
}

func writeMemberLine(out io.Writer, clusterName string, m graphmlidx.ResolvedItem, hasFASTA bool, format outputFormat) error {
	if format == formatTSV {
		if !hasFASTA {
			_, err := fmt.Fprintf(out, "%s\t%s\n", clusterName, m.Name)
			return err
		}
		_, err := fmt.Fprintf(out, "%s\t%s\t%t\t%d\t%s\n", clusterName, m.Name, m.InFASTA, m.Length, m.Description)
		return err
	}
	if !hasFASTA {
		_, err := fmt.Fprintf(out, "  %s\n", m.Name)
		return err
	}
	if m.InFASTA {
		if m.Description != "" {
			_, err := fmt.Fprintf(out, "  %s\tlength=%d\t%s\n", m.Name, m.Length, m.Description)
			return err
		}
		_, err := fmt.Fprintf(out, "  %s\tlength=%d\n", m.Name, m.Length)
		return err
	}
	_, err := fmt.Fprintf(out, "  %s\tin_fasta=false\n", m.Name)
	return err
}

type itemsFlags struct {
	ClusterFlags
	Item        flags.Repeating          `subcmd:"item,,item/contig name to look up (repeatable)"`
	Queries     string                   `subcmd:"queries,,file of item names (FASTA headers or one per line; supports .gz)"`
	Seq         flags.Repeating          `subcmd:"seq,,sequence query to locate in --fasta-index and map to clusters (repeatable)"`
	RC          bool                     `subcmd:"rc,false,also search reverse complement for --seq"`
	MinClusters int                      `subcmd:"min-clusters,0,minimum number of clusters per item"`
	MaxClusters int                      `subcmd:"max-clusters,0,'maximum number of clusters per item (0 for unlimited)'"`
	Histogram   bool                     `subcmd:"histogram,false,report the distribution of how many items belong to N clusters"`
	Summary     bool                     `subcmd:"summary,false,include total cluster and item counts summary header in text mode"`
	FASTAIndex  string                   `subcmd:"fasta-index,,optional FASTA index (.fidx) to annotate items or match sequences"`
	FromFASTA   bool                     `subcmd:"from-fasta,false,resolve all sequence entries in --fasta-index against the GraphML index"`
	Format      flags.Enum[outputFormat] `subcmd:"format,text,'output format: text, tsv, or json'"`
	Output      string                   `subcmd:"output,,output file path (defaults to stdout)"`
}

type itemsCommand struct {
	in  io.Reader
	out io.Writer
}

func (c *itemsCommand) run(ctx context.Context, values any, args []string) error {
	itf := values.(*itemsFlags)
	if itf.MinClusters < 0 || itf.MaxClusters < 0 {
		return errors.New("--min-clusters and --max-clusters must be >= 0")
	}
	if (itf.FromFASTA || len(itf.Seq.Values) > 0) && itf.FASTAIndex == "" {
		return errors.New("--from-fasta and --seq require --fasta-index")
	}

	idx, err := openGraphIndex(ctx, c.in, args[0], itf.ClusterFlags, false)
	if err != nil {
		return err
	}
	fidx, err := openOptionalFASTAIndex(itf.FASTAIndex)
	if err != nil {
		return err
	}
	out, commit, err := openCommandOutput(c.out, itf.Output)
	if err != nil {
		return err
	}

	if itf.Histogram {
		return commit(writeMultiplicityHistogram(out, idx, fidx, itf.Format.Value))
	}

	resolved, hasFASTA, err := c.resolveItems(ctx, idx, fidx, itf, args[1:])
	if err != nil {
		return commit(err)
	}
	if itf.Summary && itf.Format.Value == formatText {
		if _, err := fmt.Fprintf(out, "total_clusters=%d\tmatched_items=%d\n", idx.NumClusters(), len(resolved)); err != nil {
			return commit(err)
		}
	}
	return commit(writeResolvedItems(out, resolved, hasFASTA, itf.Format.Value))
}

func (c *itemsCommand) resolveItems(ctx context.Context, idx *graphmlidx.T, fidx *fastaindex.T, itf *itemsFlags, posItems []string) ([]graphmlidx.ResolvedItem, bool, error) {
	hasFASTA := fidx != nil
	if len(itf.Seq.Values) > 0 {
		out, err := resolveSeqItems(idx, fidx, itf)
		return out, hasFASTA, err
	}
	queries, err := c.collectItemQueries(ctx, itf, posItems)
	if err != nil {
		return nil, hasFASTA, err
	}
	if len(queries) > 0 {
		return resolveNamedItems(idx, fidx, queries, itf), hasFASTA, nil
	}
	if itf.FromFASTA {
		res := idx.LookupFASTAIndex(fidx, true)
		return filterByClusterRange(res.Items, itf.MinClusters, itf.MaxClusters), hasFASTA, nil
	}
	var out []graphmlidx.ResolvedItem
	for info := range idx.Items() {
		if matchClusterRange(len(info.Clusters), itf.MinClusters, itf.MaxClusters) {
			it, _ := idx.LookupItem(info.Name, fidx)
			out = append(out, it)
		}
	}
	return out, hasFASTA, nil
}

func resolveSeqItems(idx *graphmlidx.T, fidx *fastaindex.T, itf *itemsFlags) ([]graphmlidx.ResolvedItem, error) {
	var out []graphmlidx.ResolvedItem
	for _, seq := range itf.Seq.Values {
		hits, err := idx.FindSequences([]byte(seq), fidx, itf.RC)
		if err != nil {
			return nil, err
		}
		out = append(out, filterByClusterRange(hits, itf.MinClusters, itf.MaxClusters)...)
	}
	return out, nil
}

func (c *itemsCommand) collectItemQueries(ctx context.Context, itf *itemsFlags, posItems []string) ([]string, error) {
	queries := make([]string, 0, len(itf.Item.Values)+len(posItems))
	queries = append(queries, itf.Item.Values...)
	queries = append(queries, posItems...)
	if itf.Queries == "" {
		return queries, nil
	}
	fileQ, err := readQueryLines(ctx, c.in, itf.Queries)
	if err != nil {
		return nil, err
	}
	return append(queries, fileQ...), nil
}

func resolveNamedItems(idx *graphmlidx.T, fidx *fastaindex.T, queries []string, itf *itemsFlags) []graphmlidx.ResolvedItem {
	out := make([]graphmlidx.ResolvedItem, 0, len(queries))
	for _, q := range queries {
		it, _ := idx.LookupItem(q, fidx)
		if matchClusterRange(len(it.Clusters), itf.MinClusters, itf.MaxClusters) {
			out = append(out, it)
		}
	}
	return out
}

func filterByClusterRange(items []graphmlidx.ResolvedItem, minC, maxC int) []graphmlidx.ResolvedItem {
	out := make([]graphmlidx.ResolvedItem, 0, len(items))
	for _, it := range items {
		if matchClusterRange(len(it.Clusters), minC, maxC) {
			out = append(out, it)
		}
	}
	return out
}

func matchClusterRange(n, minC, maxC int) bool {
	if n < minC {
		return false
	}
	if maxC > 0 && n > maxC {
		return false
	}
	return true
}

func readQueryLines(ctx context.Context, defaultIn io.Reader, path string) ([]string, error) {
	if path == "-" {
		path = ""
	}
	in, closeIn, err := cliutil.OpenInput(defaultIn, path)
	if err != nil {
		return nil, err
	}
	defer func() { _ = closeIn() }()

	sc := bufio.NewScanner(in)
	var queries []string
	for sc.Scan() {
		if err := ctx.Err(); err != nil {
			return nil, err
		}
		line := strings.TrimSpace(sc.Text())
		if line == "" {
			continue
		}
		if strings.HasPrefix(line, ">") {
			fields := strings.Fields(strings.TrimSpace(line[1:]))
			if len(fields) > 0 {
				queries = append(queries, fields[0])
			}
			continue
		}
		queries = append(queries, line)
	}
	return queries, sc.Err()
}

type histogramOutput struct {
	TotalClusters       int64                       `json:"total_clusters"`
	TotalItems          int64                       `json:"total_items"`
	ItemsByClusterCount []graphml.MultiplicityCount `json:"items_by_cluster_count"`
}

func writeMultiplicityHistogram(out io.Writer, idx *graphmlidx.T, fidx *fastaindex.T, format outputFormat) error {
	st := idx.StatsWithFASTA(fidx)
	var hist []graphml.MultiplicityCount
	var totalClusters, totalItems int64
	totalClusters = int64(idx.NumClusters())
	if st.Clusters != nil {
		totalClusters = st.Clusters.NumClusters
		totalItems = st.Clusters.NumItems
		hist = st.Clusters.ItemsByClusterCount
	}
	if format == formatJSON {
		return cliutil.WriteJSON(out, histogramOutput{
			TotalClusters:       totalClusters,
			TotalItems:          totalItems,
			ItemsByClusterCount: hist,
		})
	}
	if format == formatText {
		if _, err := fmt.Fprintf(out, "total_clusters=%d\ttotal_items=%d\n", totalClusters, totalItems); err != nil {
			return err
		}
	}
	for _, b := range hist {
		if format == formatTSV {
			if _, err := fmt.Fprintf(out, "%d\t%d\n", b.Clusters, b.Items); err != nil {
				return err
			}
			continue
		}
		if _, err := fmt.Fprintf(out, "clusters=%d\titems=%d\n", b.Clusters, b.Items); err != nil {
			return err
		}
	}
	return nil
}

func writeResolvedItems(out io.Writer, items []graphmlidx.ResolvedItem, hasFASTA bool, format outputFormat) error {
	if format == formatJSON {
		return cliutil.WriteJSON(out, items)
	}
	for _, it := range items {
		if err := writeResolvedItemLine(out, it, hasFASTA, format); err != nil {
			return err
		}
	}
	return nil
}

func writeResolvedItemLine(out io.Writer, it graphmlidx.ResolvedItem, hasFASTA bool, format outputFormat) error {
	clusterList := strings.Join(it.Clusters, "|")
	if format == formatTSV {
		if !hasFASTA {
			_, err := fmt.Fprintf(out, "%s\t%d\t%s\n", it.Name, len(it.Clusters), clusterList)
			return err
		}
		_, err := fmt.Fprintf(out, "%s\t%d\t%s\t%t\t%d\t%s\n", it.Name, len(it.Clusters), clusterList, it.InFASTA, it.Length, it.Description)
		return err
	}
	var sb strings.Builder
	fmt.Fprintf(&sb, "%s\tclusters=%d", it.Name, len(it.Clusters))
	if len(it.Clusters) > 0 {
		fmt.Fprintf(&sb, " (%s)", clusterList)
	}
	if hasFASTA {
		if it.InFASTA {
			fmt.Fprintf(&sb, "\tfasta_length=%d", it.Length)
			if it.Description != "" {
				fmt.Fprintf(&sb, "\t%s", it.Description)
			}
		} else {
			sb.WriteString("\tin_fasta=false")
		}
	}
	sb.WriteByte('\n')
	_, err := io.WriteString(out, sb.String())
	return err
}

type dirFlag graphmlidx.Direction

var dirFlagValues = map[string]dirFlag{
	"out":  dirFlag(graphmlidx.DirOut),
	"in":   dirFlag(graphmlidx.DirIn),
	"both": dirFlag(graphmlidx.DirBoth),
}

func (dirFlag) EnumValues() map[string]dirFlag {
	return dirFlagValues
}

type neighborsFlags struct {
	Node   flags.Repeating          `subcmd:"node,,node ID to inspect (repeatable)"`
	Dir    flags.Enum[dirFlag]      `subcmd:"dir,both,'edge direction: out, in, or both'"`
	Format flags.Enum[outputFormat] `subcmd:"format,text,'output format: text, tsv, or json'"`
	Output string                   `subcmd:"output,,output file path (defaults to stdout)"`
}

type neighborsCommand struct {
	in  io.Reader
	out io.Writer
}

type nodeNeighborsResult struct {
	Node      string   `json:"node"`
	InDegree  int      `json:"in_degree"`
	OutDegree int      `json:"out_degree"`
	Neighbors []string `json:"neighbors"`
}

func (c *neighborsCommand) run(ctx context.Context, values any, args []string) error {
	nf := values.(*neighborsFlags)
	nodes := make([]string, 0, len(nf.Node.Values)+len(args)-1)
	nodes = append(nodes, nf.Node.Values...)
	nodes = append(nodes, args[1:]...)
	if len(nodes) == 0 {
		return errors.New("specify at least one node via positional argument or --node")
	}

	idx, err := openGraphIndex(ctx, c.in, args[0], ClusterFlags{}, false)
	if err != nil {
		return err
	}

	results := make([]nodeNeighborsResult, 0, len(nodes))
	for _, id := range nodes {
		inD, outD, ok := idx.Degree(id)
		if !ok {
			return fmt.Errorf("node %q not found", id)
		}
		nbrs, _ := idx.Neighbors(id, graphmlidx.Direction(nf.Dir.Value))
		results = append(results, nodeNeighborsResult{
			Node:      id,
			InDegree:  inD,
			OutDegree: outD,
			Neighbors: nbrs,
		})
	}

	out, commit, err := openCommandOutput(c.out, nf.Output)
	if err != nil {
		return err
	}
	return commit(writeNeighbors(out, results, nf.Format.Value))
}

func writeNeighbors(out io.Writer, results []nodeNeighborsResult, format outputFormat) error {
	if format == formatJSON {
		return cliutil.WriteJSON(out, results)
	}
	for _, r := range results {
		list := strings.Join(r.Neighbors, ",")
		if format == formatTSV {
			if _, err := fmt.Fprintf(out, "%s\t%d\t%d\t%s\n", r.Node, r.InDegree, r.OutDegree, list); err != nil {
				return err
			}
			continue
		}
		if _, err := fmt.Fprintf(out, "%s\tin=%d out=%d neighbors=[%s]\n", r.Node, r.InDegree, r.OutDegree, list); err != nil {
			return err
		}
	}
	return nil
}

func attrVal(attrs []graphml.Attr, name string) string {
	for _, a := range attrs {
		if a.Name == name || a.Key == name {
			return a.Value
		}
	}
	return ""
}

func firstOrEmpty(s []string) string {
	if len(s) == 0 {
		return ""
	}
	return s[0]
}
