package nanowarp

import (
	"context"
	"io"
	"math"
	"math/bits"
	"math/cmplx"
	"slices"

	"github.com/neputevshina/nanowarp/dspio"
	"github.com/neputevshina/nanowarp/oscope"
	"gonum.org/v1/gonum/cmplxs"
	"gonum.org/v1/gonum/floats"
)

// WarperOverlap is the grain overlap factor for the warping part of the algorithm.
const WarperOverlap = 6

const defaultSparsity = 15

type warper struct {
	nfft   int     // DFT size, a composite of some small prime factors
	nbuf   int     // Effective window size, nbuf<nfft
	hop    int     // Window output hop size
	nbins  int     // nfft/2+1, Number of DFT bins
	olap   int     // nbuf/hop, Window ovelap
	osamp  float64 // nfft/nbuf, Zero-padding ratio
	gosamp float64 // Given osamp

	root *Nanowarp

	fft Fourier

	// PGHI-related
	arm     []bool    // Done mask
	heap    hp        // Heap
	arrows  [][2]int  // Integration directions for next frame
	parrows [][2]int  // Current integration directions
	trace   []float64 // Ridge accumulator
	ftrace  []float64 // Filtered trace
	ridges  []uint    // Extracted ridges

	prevstretch float64 // Previous frame stretch, see [wbufs.Mp]

	norm, wgain float64 // Global normalization factor and grain-only normalization factor

	a wbufs
}

type wbufs struct {
	S, Mid, Fmid         []float64      // Scratch buffers
	F, M, P              []float64      `size:"nbins"` // Magnitudes: future, current and previous
	Fa, Ma               []float64      `size:"nbins"` // Compensated magnitudes for arrows
	Ph                   []float64      `size:"nbins"` // Current phase
	Past                 []float64      // Phase accumulator
	Fadv, Tadv           []float64      // Partial derivatives of phase
	W, Wr, Wd, Wt        []float64      // Window functions: analysis, synthesis (dual), derivative of W, time-weighted W
	X, Fx, Y, Xd, Xt, Pp []complex128   // Complex spectra
	Fd, Ft               []complex128   // Future reassignment
	C, Co                [][]complex128 // Channel differences, original channels
	Mp, Fl, Xl           []float64      `size:"nbins"` // [warper.compensate] factor cache
	FmtA, FmtB           []float64      `size:"nbins"` // Formant EQ
}

func warperNew(nbuf, osamp, nch int, nanowarp *Nanowarp) (n *warper) {
	fft := nanowarp.opts.MakeFFT(nbuf * osamp)
	nfft := fft.Len()
	nbuf = nfft / osamp
	n = &warper{
		fft:    fft,
		nfft:   nfft,
		nbins:  nfft/2 + 1,
		nbuf:   nbuf,
		hop:    nbuf / WarperOverlap,
		olap:   WarperOverlap,
		osamp:  float64(nfft) / float64(nbuf),
		gosamp: float64(osamp),
		root:   nanowarp,
	}
	a := &n.a

	makeslices(a, n.nbins, nfft, nch, 0)
	n.arm = make([]bool, n.nbins)

	s := func(w []float64) []float64 {
		return w[:nbuf]
	}
	kaiser(s(a.W), 3)
	windowDx(s(a.Wd), s(a.W))
	windowT(s(a.Wt), s(a.W))
	n.wgain = windowDualUniform(s(a.Wr), s(a.W), n.hop)

	n.norm = float64(nfft) * float64(n.olap) * n.wgain

	n.heap = make(hp, n.nbins)
	n.heap = make(hp, 2*n.nbins) // 2 for future and past.
	n.parrows = make([][2]int, 0, n.nbins*2)
	n.arrows = make([][2]int, 0, n.nbins*2)
	n.ridges = make([]uint, n.nbins)
	n.trace = make([]float64, n.nbins)
	n.ftrace = make([]float64, n.nbins)

	return
}

func (n *warper) process(ctx context.Context, in dspio.GrainSeeker, out *dspio.GrainWriter,
	scanstream chan Phasorpoint, resamp *Phasor, endj float64, nvls *Envelopes) error {

	nch := in.NchRead()

	get := func() [][]float64 { return make2[float64](nch, n.nbuf) }
	progress := n.root.opts.Progress

	lead := get()
	future := get()
	grain := get()

	if progress != nil {
		progress <- Progress{
			Current: 0,
			End:     endj,
			Process: `Warping`}
	}
	var err, srr error
	init := true
	// FIXME This is stupid.
	scan, _ := NewPhasor([]Phasorpoint{Pp(0, 0)})
	scan.Mutate(func(p []Phasorpoint) []Phasorpoint {
		return append(p, <-scanstream)
	})
	hop := float64(n.hop)
	for oj := -n.nbuf / 2; err == nil; oj += n.hop {
		select {
		case <-ctx.Done():
			err = ctx.Err()
			if err == context.Canceled {
				err = nil
			}
			return err
		default:
		}

		j := float64(oj)
		if j > scan.elems[len(scan.elems)-1].J {
			scan.Mutate(func(p []Phasorpoint) []Phasorpoint {
				str := <-scanstream
				if str == (Phasorpoint{}) {
					srr = io.EOF
					return p
				}
				return append(p, str)
			})
		}
		i := int(scan.SampleJ(j))
		ni := int(scan.SampleJ(j + hop))
		s := 1 / scan.Dy(j)      // Stretch, inverse of scan speed, which Dy is.
		ns := 1 / scan.Dy(j+hop) // Stretch for next grain.
		ej := resamp.SampleI(j)  // j for envelopes, corrected for resampling.

		// Because of new parallel architecture, it's actually faster
		// to not limit sending to this channel by a period.
		//
		// With limiting we get 1:58, without it we get 1:38.
		if progress != nil {
			progress <- Progress{
				Current: float64(j),
				End:     endj,
				Process: `Warping`}
		}

		n.root.seekmux.Lock()
		// 1-grain lookahead for ridge detector.
		// TODO If “const ana - var syn” hop size for shrinks scheme will
		//	be implemented, lookahead might become unnecessary.
		if init {
			srr = in.GrainSeek(nil, int64(i-n.nbuf/2), lead)
		} else {
			for ch := range nch {
				copy(lead[ch], future[ch])
			}
		}
		srr = in.GrainSeek(srr, int64(ni-n.nbuf/2), future)
		n.root.seekmux.Unlock()

		if srr != nil && srr != io.EOF {
			return srr
		}

		resets := n.root.opts.Resets
		reset := resets >= -1 && scan.reverseReset(j)
		fsh := 0.
		esz := defaultSparsity
		if nvls.Formant != nil {
			fsh = twelveedo(nvls.Formant.Sample(ej))
		}
		if nvls.Sparsity != nil {
			// The user-facing scale is a lie, fmtshift can only work with odd-sized filters.
			// This choice was made to protect user from thinking about
			// quantization of this parameter.
			esz = clamp(3, 450, int(nvls.Sparsity.Sample(ej)))*2 | 1
		}
		normal, diff, mags := n.advance(lead, future, s, ns, reset, resets == -1, init)
		n.fmtshift(mags, normal, fsh, esz)
		n.synthesize(grain, normal, diff)

		if n.root.opts.Onsets && s != 1 {
			for ch := range nch {
				clear(grain[ch])
			}
		}

		_, err = out.GrainWrite(nil, grain)
		if err != nil {
			return err
		}
		if srr == io.EOF { // Final frame
			if progress != nil {
				progress <- Progress{
					Current: endj,
					End:     endj,
					Process: `Warping`}
			}
			break
		}
		init = false
	}
	return err
}

// advance constructs the next frame of the output.
func (n *warper) advance(ingrain, nextgrain [][]float64, s, sf float64, reset, smoothreset, init bool) (normal []complex128, diff [][]complex128, mag []float64) {
	a := &n.a
	hp := n.root.opts.Hyperparams
	nch := len(ingrain)
	enfft := func(x []complex128, w, grain []float64) {
		clear(a.S)
		copy(a.S, grain)
		mul(a.S, w)
		n.fft.Coefficients(x, a.S)
	}

	if init {
		clear(a.Mid)
		for ch := range ingrain {
			add(a.Mid, ingrain[ch])
			enfft(a.C[ch], a.W, ingrain[ch])
			copy(a.Co[ch], a.C[ch])
		}
		enfft(a.X, a.W, a.Mid)
		cmplxs.Abs(a.M, a.X)
		copy(a.Ma, a.M)
		enfft(a.Xd, a.Wd, a.Mid)
		enfft(a.Xt, a.Wt, a.Mid)
	} else {
		for ch := range ingrain {
			enfft(a.C[ch], a.W, ingrain[ch])
			copy(a.Co[ch], a.C[ch])
		}
		// TODO No need to copy, just swap what swaps.
		copy(a.Mid, a.Fmid)
		copy(a.X, a.Fx)
		copy(a.M, a.F)
		copy(a.Ma, a.Fa)
		copy(a.Xd, a.Fd)
		copy(a.Xt, a.Ft)
		copy(a.Xl, a.Fl)
		// a.Mid, a.Fmid = a.Fmid, a.Mid
		// a.X, a.Fx = a.Fx, a.X
		// a.M, a.F = a.F, a.M
		// a.Ma, a.Fa = a.Fa, a.Ma
		// a.Xd, a.Fd = a.Fd, a.Xd
		// a.Xt, a.Ft = a.Ft, a.Xt
		// a.Xl, a.Fl = a.Fl, a.Xl
	}

	clear(a.Fmid)
	for ch := range nextgrain {
		add(a.Fmid, nextgrain[ch])
	}
	enfft(a.Fx, a.W, a.Fmid)
	cmplxs.Abs(a.F, a.Fx)
	copy(a.Fa, a.F)
	// Calculate modified window spectra.
	enfft(a.Fd, a.Wd, a.Fmid)
	enfft(a.Ft, a.Wt, a.Fmid)

	// Encode stereo phase differences and stretch mid only, keep original magnitudes.
	// NB: Phase difference in polar coordinates is complex division in cartesian.
	//     Phase sum is conversely a multiply.
	//     Hypot and multiplication are always cheaper than Atan2 and Sincos.
	//
	// See Altoè, A. (2012). A transient-preserving audio time-stretching algorithm and a
	// real-time realization for a commercial music product
	for w := range a.X {
		a.Y[w] = safediv(a.X[w], complex(a.M[w], 0))
		for ch := range nch {
			a.C[ch][w] = safediv(a.C[ch][w], a.Y[w])
		}
	}

	if n.root.opts.TriplicationFix > 0 {
		for w := range a.X {
			// Limit the horizontal bin displacement by reshaping the phase gradient norm.
			// Should be a more consistent method than simply cutting mags by LGD threshold.
			//
			// TODO Deduce correct formulas from log sweeps: olap 6 8x sweep vs. olap 48 1x sweep.
			if a.F[w] > 0 {
				disp := abs((grainwrap(n.nbuf, lgd(a.Fx[w], a.Ft[w])) / float64(n.nbuf/2)))
				if disp == 1 {
					a.Fl[w] = 0
					a.Fa[w] = 0
					continue
				}
				switch n.root.opts.TriplicationFix {
				case 1:
					// Best in 10kHz+. Should be the ideal, but isn't.
					a.Fl[w] = (1 - min(1, disp*sf)) / (1 - disp)
				case 2:
					// Best sweep response in mid to high frequencies.
					// Best meaning most similar to the ground truth sweep
					// of the same speed.
					a.Fl[w] = math.Sqrt((1 - min(1, disp*sf)) / (1 - disp))
				case 3:
					// Dumb linear model, doesn't correspond to anything.
					a.Fl[w] = max(0, 1-disp*sf)
				}
				a.Fl[w] = clamp(0, 1, a.Fl[w])
				a.Fa[w] *= a.Fl[w]
			}
		}
	} else {
		fill(a.Fl, 1)
	}

	// Obtain PGHI with lookahead... (1)
	var arrows [][2]int
	switch n.root.opts.Quality {
	case -1:
		arrows = n.bruteforcearrows(a.Ma, a.Fa, n.arrows, n.ridges)
	default:
		// Once there was a switch to bruteforcearrows based on kurtosis.
		// See commit f65b5b7f45eb58cdb8d4618b6ba97026d0ee3876 and before.
		arrows = n.pghiarrows(a.Ma, a.Fa, n.arrows, n.ridges)
	}

	trace := n.trackridges(n.ftrace, n.trace, n.ridges, hp.HighRidgeHeight, hp.InfluenceRadius)

	// Calculate partial derivatives of the phase.
	//
	// See Flandrin, P. et al. (2002). Time-frequency reassignment: from principles to algorithms
	//
	// TODO Probably it will be more numerically stable to limit the phase accuum to
	// 0..1 and scale back to -π..π range at the poltocar conversion.
	// fadv must return 0..1 accordingly, simply defer π multiplication until the end.
	for w := range a.X {
		if a.M[w] == 0 {
			a.Fadv[w] = 0
			a.Tadv[w] = 0
			continue
		}
		a.Fadv[w] = bitsafe(fadv(a.X, a.Xt, s, n.osamp, w))
		a.Tadv[w] = bitsafe(tadv(a.X, a.Xd, float64(n.nfft)/float64(n.hop)/2, w))
	}

	// ...but integrate using previous arrows. (1)
	n.pghiintegrate(n.parrows, a.Fadv, a.Tadv, a.Ph, a.Past)
	n.parrows = n.parrows[:len(arrows)]
	copy(n.parrows, arrows)

	// Generate compensation EQ.
	if s != n.prevstretch {
		n.compensate(a.Mp, s, float64(n.root.fs))
	}
	n.prevstretch = s

	u := float64(hp.LongRidgeLength) * max(1, s)
	for w := range a.Y {
		// Reset if speed is 1, bypass short ridges.
		if reset && !smoothreset && trace[w] <= u {
			a.Ph[w] = cmplx.Phase(a.X[w])
			a.Y[w] = 1
			for ch := range nch {
				a.C[ch][w] = a.Co[ch][w]
			}
			continue
		}
		// Receive normals from the current phase and apply energy
		// compensation and reshape output mags by LGD if not resetting.
		a.Y[w] = cmplx.Rect(a.Mp[w]*a.Xl[w], a.Ph[w])
	}
	// TODO No need to copy, just swap.
	copy(a.P, a.M)
	copy(a.Past, a.Ph)

	return a.Y, a.C, a.M
}

func (n *warper) fmtshift(M []float64, normal []complex128, fsh float64, width int) {
	// This is true envelope algorithm, but with box blur instead of cepstrum.
	//
	// Axel Roebel, Xavier Rodet. Efficient Spectral Envelope Estimation and its application to pitch shifting and
	// envelope preservation. International Conference on Digital Audio Effects, Sep 2005, Madrid, Spain. pp.30-35.
	//
	// https://hal.science/hal-01161334/document
	if fsh == 0 {
		return
	}
	a := n.a
	nbins := n.nbins

	width |= 1 // Even-sized filter will drift peaks.

	s, o := a.FmtA, a.FmtB
	// While maximizing with original, box blur is applied multiple times,
	// effectively approaching gaussian.
	filt := func() {
		half := width/2 + 1
		o[0] = sum(s[:half]) / float64(width)
		for w := 1; w < len(s); w++ {
			l, r := 0., 0.
			if w+half-1 <= nbins-1 {
				l = s[w+half-1]
			}
			if w-half >= 0 {
				r = s[w-half]
			}
			o[w] = o[w-1] + (l-r)/float64(width)
		}
		// half := func(w int) int { return (int(math.Sqrt(float64(width*width*w)/float64(nbins)))|1)/2 + 1 }
		// o[0] = s[0]
		// for w := 1; w < len(s); w++ {
		// 	l, r := 0., 0.
		// 	if w+half(w)-1 <= nbins-1 {
		// 		l = s[w+half(w)-1]
		// 	}
		// 	if w-half(w) >= 0 {
		// 		r = s[w-half(w-1)]
		// 	}
		// 	o[w] = o[w-1] + (l-r)/float64(width)
		// }
		a.FmtA, a.FmtB = a.FmtB, a.FmtA
		s, o = a.FmtA, a.FmtB
	}

	clear(s)
	for range 6 {
		for w := range M {
			s[w] = max(s[w], M[w])
		}
		filt()
	}
	filt() // Last one so envelope gets less boxy.

	oscope.Oscope(s, oscope.Name(`envelope`), oscope.Apply(math.Log1p))
	oscope.Oscope(M, oscope.Name(`mag`), oscope.Apply(math.Log1p))

	// Resample the envelope and scale the normal by difference between
	// resampled and original envelopes (formant shift).
	// Same thing as with compensating EQ.
	on := min(nbins, int(float64(nbins)*fsh))
	for w := 1; w < on; w++ {
		var sa [6]float64
		ow, x := math.Modf(float64(w) / fsh)
		copy(sa[max(6/2-w, 0):], s[max(0, int(ow)-6/2):])
		if int(ow) >= nbins {
			break
		}
		normal[w] *= complex(bitsafe(bsplinemix(sa, x)/s[w]), 0)
	}
	fill(normal[on:], 0)
}

func (n *warper) synthesize(outgrain [][]float64, normal []complex128, diff [][]complex128) {
	a := &n.a
	defft := func(out []float64, x []complex128) {
		n.fft.Sequence(a.S, x)
		floats.Scale(1/n.norm, a.S)
		mul(a.S, a.Wr)
		copy(out, a.S)
	}

	for ch := range outgrain {
		// Add stereo phase differences back through multiplication.
		mul(diff[ch], normal)
		defft(outgrain[ch], diff[ch])
	}
}

// Bitmasks for integration directions.
// Each ridge is encoded as a 3-bit mask.
const (
	right = 1 << iota
	down
	up
	ridgemask = right | down | up
)

func (n *warper) trackridges(out, trace []float64, ridges []uint, HighRidgeHeight, InfluenceRadius int) []float64 {
	for w, v := range ridges {
		p := boolfloat(bits.OnesCount(v&(ridgemask<<3)) >= 2)
		trace[w] = trace[w]*p + p
	}
	// Propagate vertically.
	l := -1
	for i := range trace {
		if l < 0 && trace[i] != 0 {
			l = i
		}
		if l >= 0 && trace[i] == 0 {
			v := slices.Max(trace[l:i])
			// Reset the track on a PGHI-detected transient.
			if i-l >= HighRidgeHeight {
				v = 0
			}
			fill(trace[l:i], v)
		}
		if trace[i] == 0 {
			l = -1
		}
	}
	if l > 0 {
		fill(trace[l:], slices.Max(trace[l:]))
	}
	// Propagate each trace to its native (per PGHI directions) region of influence,
	// limited by InfluenceRadius hyperparameter.
	clear(out)
	for w, v := range trace {
		if v == 0 {
			continue
		}
		for e := w - 1; e >= 0 && w-e <= InfluenceRadius; e-- {
			if trace[e] == 0 && ridges[e]&(down<<3) > 0 {
				out[e] = trace[w]
			} else {
				break
			}
		}
		for e := w + 1; e < len(trace) && e-w <= InfluenceRadius; e++ {
			if trace[e] == 0 && ridges[e]&(up<<3) > 0 {
				out[e] = trace[w]
			} else {
				break
			}
		}
	}
	// Add original traces to the output.
	for w, v := range trace {
		if v == 0 {
			continue
		}
		out[w] = v
	}
	return out
}

// pghiarrows calculates integration directions from a pair of magnitude
// buffers using a priority queue.
//
// See Průša, Z., & Holighaus, N. (2017). Phase vocoder done right.
// (https://arxiv.org/pdf/2202.07382)
func (n *warper) pghiarrows(M, F []float64, arrows [][2]int, ridges []uint) [][2]int {
	n.heap = n.heap[:n.nbins]
	fill(n.arm, true)
	for w := range M {
		n.heap[w] = heaptriple{M[w], w, -1}
		ridges[w] <<= 3
	}
	heapInit(&n.heap)
	arrows = arrows[:0]

	narm := n.nbins
	for len(n.heap) > 0 {
		if narm == 0 {
			break
		}
		h := heapPop(&n.heap)
		w := h.w
		switch h.t {
		case -1:
			if n.arm[w] {
				arrows = append(arrows, [2]int{w, right})
				ridges[w] |= right << 3
				n.arm[w] = false
				narm--
				heapPush(&n.heap, heaptriple{F[w], w, 0})
			}
		case 0:
			if w >= 1 && n.arm[w-1] {
				arrows = append(arrows, [2]int{w, down})
				ridges[w] |= down
				n.arm[w-1] = false
				narm--
				heapPush(&n.heap, heaptriple{F[w-1], w - 1, 0})
			}
			if w < n.nbins-1 && n.arm[w+1] {
				arrows = append(arrows, [2]int{w, up})
				ridges[w] |= up
				n.arm[w+1] = false
				narm--
				heapPush(&n.heap, heaptriple{F[w+1], w + 1, 0})
			}
		}
	}
	return arrows
}

// bruteforcearrows calculates integration directions from local magnitude maxima.
//
// It is ≈5 times faster than PGHI, but much less accurate.
func (n *warper) bruteforcearrows(M, F []float64, arrows [][2]int, ridges []uint) [][2]int {
	fill(n.arm, true)
	for w := range M {
		ridges[w] <<= 3
	}
	arrows = arrows[:0]

	// Draw arrows from bottom to top, adding each from direction of the largest neighbor.
	// for w := n.nbins - 1; w >= 1; w-- { // Top to bottom, less similar to PGHI.
	for w := 1; w <= n.nbins-1; w++ {
		d := 0
		top := 0.
		if M[w] >= top {
			d = right
			top = M[w]
		}
		if w < n.nbins-1 && F[w+1] > top {
			d = down
			top = F[w+1]
		}
		if w > 0 && F[w-1] > top && n.arm[w-1] {
			d = up
		}

		switch d {
		case right:
			arrows = append(arrows, [2]int{w, right})
			ridges[w] |= right << 3
		case up:
			arrows = append(arrows, [2]int{w - 1, up})
			ridges[w-1] |= up
		case down:
			arrows = append(arrows, [2]int{w + 1, down})
			ridges[w+1] |= down
			// Make sure we don't add arrows pointing back.
			n.arm[w] = false
		}
	}

	// Repair ordering: start from rights, then do ups, then do downs reversed.
	do := func(arrows [][2]int, what, save int) int {
		arrows = arrows[save:]
		save = 0
		for i, a := range arrows {
			if a[1] == what {
				arrows[save], arrows[i] = arrows[i], arrows[save]
				save++
			}
		}
		return save
	}

	save := 0
	save += do(arrows, right, save)
	save += do(arrows, up, save)
	do(arrows, down, save)
	slices.Reverse(arrows[save:])

	return arrows
}

// pghiintegrate integrates partial derivatives of phase using directions
// obtained from pghiarrows or bruteforcearrows.
func (n *warper) pghiintegrate(arrows [][2]int, Fadv, Tadv, Ph, Past []float64) {
	for _, e := range arrows {
		switch e[1] {
		case right:
			Ph[e[0]] = princarg(Past[e[0]]) + Tadv[e[0]]
		case down:
			Ph[e[0]-1] = Ph[e[0]] - Fadv[e[0]-1]
		case up:
			Ph[e[0]+1] = Ph[e[0]] + Fadv[e[0]+1]
		}
	}
}

// fadv calculates the frequency-axis phase advance value based on
// local group delay (LGD[1]) or “horizontal bin displacement” using
// time-frequency reassignment.
//
// osamp is the oversampling ratio and related to shift of the effective window
// relative to the center of full oversampled window.
// Inspired by https://ltfat.org/notes/ltfatnote042.pdf.
//
// There exists finite bin difference reassignment ([2], eq. 5.17), but it sounds
// by far worse than exact method with modified windows.
//
// [1]: Nelson, D. J. (2001). Cross-spectral methods for processing speech.
// The Journal of the Acoustical Society of America, 110(5), 2575-2592.
// [2]: Flandrin, P., Auger, F., & Chassande-Mottin, E. (2002). Time-frequency reassignment:
// from principles to algorithms. In Applications in time-frequency signal processing
// (pp. 179-204). CRC Press.
// https://hal.science/hal-00414583/document
func fadv(x, xt []complex128, stretch, osamp float64, w int) float64 {
	return -real(xt[w]/x[w])/float64(len(x))*math.Pi*stretch - math.Pi/osamp
	// TODO ↑ This exact line is the source of all mushiness.
	//      The other way to improve it is to correctly implement momentary resets.
	//
	// len(x)-1 blends better while alternating between stretched and original in Sonic Lineup,
	// but len(x) is more faithful to the resampled signal in context of pitch change, so it must be true.
	// Changing window function generation strategy is ineffective.
	//
	// A compromise:
	// return -real(xt[w]/x[w])/(float64(len(x))-1*float64(w)/float64(len(x)))*math.Pi*stretch - math.Pi/osamp
}

// tadv calculates the time-axis phase advance value based on
// channelized instantaneous frequency (CIF) or “vertical bin displacement”
// using time-frequency reassignment.
//
// It is also known as phase difference in phase vocoder.
//
// scale is the correction factor.
func tadv(x, xd []complex128, scale float64, w int) float64 {
	return (math.Pi*float64(w) + imag(xd[w]/x[w])) / scale
}

var comptanhs = [][12]float64{
	// After 1.5x stretch, log sweep response looks something like this:
	//
	// 	████🭍🬾
	// 	█████🭎🬽🭑🬽
	// 	█████████
	// 	       ↑ This point is cutpt
	//
	// This table contains log-space normalized frequency tanh curve pairs used to
	// correct these attenuations.
	//
	// This table must be sorted by first element in ascending order.
	//
	// x, a x0, a y0,   a x1,y1, askw,  cutpt, b x0,     b y0,   b x1,   b y1, bskw,
	{1.0, 0.73, 0.9797, 0.44, 1, 0.63, 0.7000, 1.0000, 0.9994, 0.6400, 0.9797, 0.63},
	{1.2, 0.79, 0.9775, 0.29, 1, 1.00, 0.6900, 1.0000, 0.9907, 0.6000, 0.9773, 0.73},
	// After this point, attenuations are ”saw-like”. Before they are “bell+shelf-like”.
	{1.5, 0.92, 0.9455, 0.29, 1, 1.10, 0.6550, 0.9400, 0.9577, 0.2800, 1.0000, 1.40},
	{1.9, 1.00, 0.8900, 0.25, 1, 1.10, 0.6685, 1.0000, 0.9020, 0.2500, 1.0000, 0.75},
	{2.0, 1.00, 0.8680, 0.26, 1, 0.90, 0.6845, 1.0000, 0.8880, 0.2600, 1.0000, 0.80},
	{3.0, 1.00, 0.7150, 0.27, 1, 0.92, 0.7530, 1.0000, 0.7655, 0.2970, 1.0000, 0.89},
	{4.0, 1.00, 0.5950, 0.25, 1, 0.88, 0.7954, 1.0000, 0.6763, 0.2700, 1.0000, 0.92},
}

func tanhstep(skew, x float64) float64 {
	return (math.Tanh(math.Pi*skew*(2*x-1)) + 1) / 2
}
func tanhterp(x0, y0, x1, y1, skew, x float64) float64 {
	return (y1-y0)*tanhstep(skew, unmix(x0, x1, x)) + y0
}

// compensate generates a stretch-adaptive EQ table for compensation of the
// spectral energy losses of imperfect phase reconstruction.
//
// The method was calibrated on log scale sweeps from 20 to 20000 Hz.
// Ascending and descending sweeps recieve the same magnitude response.
// From experiments, pure tones (sines) of any frequency are not attenuated
// so with this compensation they will get louder than they should be.
// This compromise is acceptable, since one probably wouldn't stretch pure tones.
func (n *warper) compensate(mp []float64, stretch float64, fs float64) {
	bin := func(hz float64) float64 {
		return hztobin(hz, (len(mp)-1)*2, fs)
	}
	r, _ := slices.BinarySearchFunc(comptanhs, stretch, func(v [12]float64, s float64) int {
		if v[0] < s {
			return -1
		} else if v[0] > s {
			return 1
		} else {
			return 0
		}
	})
	l := r - 1
	if r == 0 {
		l = 0
	} else if r == len(comptanhs) {
		r--
	}

	tanhpair := func(i int, y float64) float64 {
		c := comptanhs[i]
		if y < c[6] {
			return tanhterp(c[1], c[2], c[3], c[4], c[5], y)
		} else {
			return tanhterp(c[7], c[8], c[9], c[10], c[11], y)
		}
	}
	c := comptanhs
	for w := range mp {
		y := unmix(bin(20), bin(20000), float64(w))
		y = logunmix(20, 20000, mix(20, 20000, y))
		v := mix(tanhpair(l, y), tanhpair(r, y), unmix(c[l][0], c[r][0], stretch))
		mp[w] = 1 / v
	}
}

func lgd(x, xt complex128) float64 {
	return -real(xt / x)
}

func cif(x, xd complex128) float64 {
	return imag(xd/x) / math.Pi / 2
}
