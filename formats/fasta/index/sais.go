// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package index

// SA-IS (Induced Sorting Suffix Array construction, Nong, Zhang & Chan 2009)
// builds the suffix array of text in O(len(text)) time.
// text must end with a unique strictly smallest sentinel value (0).

type saSymbol interface {
	~byte | ~int32 | ~int64
}

type saIndex interface {
	~int32 | ~int64
}

func sais[C saSymbol, I saIndex](text []C, sa []I, k int) {
	n := len(text)
	switch n {
	case 0:
		return
	case 1:
		sa[0] = 0
		return
	case 2:
		if text[1] < text[0] {
			sa[0], sa[1] = 1, 0
		} else {
			sa[0], sa[1] = 0, 1
		}
		return
	}

	t := classifyTypes(text)
	bkt := make([]I, k)

	// Stage 1: sort LMS substrings by placing LMS positions at bucket ends
	// and inducing L-type then S-type suffixes.
	placeInitialLMS(text, t, sa, bkt)
	induceSAl(t, sa, text, bkt)
	induceSAs(t, sa, text, bkt)

	// Compact sorted LMS positions into sa[:n1] and name them.
	n1 := compactLMS(t, sa)
	for i := n1; i < n; i++ {
		sa[i] = -1
	}
	name := nameLMS(text, t, sa, n1)

	// Collect reduced string s1 in sa[n-n1 : n] and sort it recursively if needed.
	j := n - 1
	for i := n - 1; i >= n1; i-- {
		if sa[i] >= 0 {
			sa[j] = sa[i]
			j--
		}
	}
	sa1 := sa[:n1]
	s1 := sa[n-n1:]
	if name < n1 {
		sais(s1, sa1, name)
	} else {
		for i := range n1 {
			sa1[s1[i]] = I(i)
		}
	}

	// Stage 2: recover LMS positions in text order and induce the final suffix array.
	induceFinalLMS(text, t, sa, s1, bkt, n1)
	induceSAl(t, sa, text, bkt)
	induceSAs(t, sa, text, bkt)
}

func placeInitialLMS[C saSymbol, I saIndex](text []C, t []bool, sa, bkt []I) {
	for i := range sa {
		sa[i] = -1
	}
	getBuckets(text, bkt, true)
	for i := 1; i < len(text); i++ {
		if isLMS(t, i) {
			c := int(text[i])
			bkt[c]--
			sa[bkt[c]] = I(i)
		}
	}
}

func compactLMS[I saIndex](t []bool, sa []I) int {
	n1 := 0
	for i := range len(sa) {
		if p := int(sa[i]); p > 0 && isLMS(t, p) {
			sa[n1] = I(p)
			n1++
		}
	}
	return n1
}

func induceFinalLMS[C saSymbol, I saIndex](text []C, t []bool, sa, s1, bkt []I, n1 int) {
	n := len(text)
	j := 0
	for i := 1; i < n; i++ {
		if isLMS(t, i) {
			s1[j] = I(i)
			j++
		}
	}
	for i := range n1 {
		sa[i] = s1[sa[i]]
	}
	for i := n1; i < n; i++ {
		sa[i] = -1
	}
	getBuckets(text, bkt, true)
	for i := n1 - 1; i >= 0; i-- {
		p := sa[i]
		sa[i] = -1
		c := int(text[p])
		bkt[c]--
		sa[bkt[c]] = p
	}
}

func classifyTypes[C saSymbol](text []C) []bool {
	n := len(text)
	t := make([]bool, n)
	t[n-1] = true
	for i := n - 2; i >= 0; i-- {
		t[i] = text[i] < text[i+1] || (text[i] == text[i+1] && t[i+1])
	}
	return t
}

func isLMS(t []bool, i int) bool {
	return i > 0 && t[i] && !t[i-1]
}

func getBuckets[C saSymbol, I saIndex](text []C, bkt []I, end bool) {
	clear(bkt)
	for _, c := range text {
		bkt[int(c)]++
	}
	var sum I
	for i, cnt := range bkt {
		sum += cnt
		if end {
			bkt[i] = sum
		} else {
			bkt[i] = sum - cnt
		}
	}
}

func induceSAl[C saSymbol, I saIndex](t []bool, sa []I, text []C, bkt []I) {
	getBuckets(text, bkt, false)
	for i := range len(sa) {
		j := int(sa[i]) - 1
		if j >= 0 && !t[j] {
			c := int(text[j])
			sa[bkt[c]] = I(j)
			bkt[c]++
		}
	}
}

func induceSAs[C saSymbol, I saIndex](t []bool, sa []I, text []C, bkt []I) {
	getBuckets(text, bkt, true)
	for i := len(sa) - 1; i >= 0; i-- {
		j := int(sa[i]) - 1
		if j >= 0 && t[j] {
			c := int(text[j])
			bkt[c]--
			sa[bkt[c]] = I(j)
		}
	}
}

func nameLMS[C saSymbol, I saIndex](text []C, t []bool, sa []I, n1 int) int {
	name := 0
	prev := -1
	for i := range n1 {
		pos := int(sa[i])
		diff := prev < 0 || lmsDiff(text, t, prev, pos)
		if diff {
			name++
			prev = pos
		}
		sa[n1+pos/2] = I(name - 1)
	}
	return name
}

func lmsDiff[C saSymbol](text []C, t []bool, a, b int) bool {
	n := len(text)
	for d := 0; ; d++ {
		if a+d == n || b+d == n || text[a+d] != text[b+d] || t[a+d] != t[b+d] {
			return true
		}
		if d > 0 && (isLMS(t, a+d) || isLMS(t, b+d)) {
			return !isLMS(t, a+d) || !isLMS(t, b+d)
		}
	}
}
