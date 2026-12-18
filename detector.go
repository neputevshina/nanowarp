package nanowarp

import (
	"io"
	"math"
	"math/cmplx"
	"slices"

	"github.com/neputevshina/nanowarp/dspio"
	"github.com/neputevshina/pffft"
)

// sfscale is the number of log-mapped bins in [detector.superflux].
const sfscale = 128

type detector struct {
	root *Nanowarp

	nfft  int
	nbuf  int
	nch   int
	nbins int
	hop   int
	fs    int
	m     *mediator[float64, bang]

	fft *pffft.PFFFT

	bendtabl, bendtabr []int

	a dbufs
}
type dbufs struct {
	S, Wf, Wr     []float64
	N, A, B, X, Y []float64 `size:"nbins"`
	L, PL, PPL    [][]complex128
}

func detectorNew(nfft, fs, nch int, onsetevery int, nanowarp *Nanowarp) (n *detector) {
	nfft = pffft.NearestNfft(nfft)
	nbuf := nfft
	nbins := nfft/2 + 1
	olap := 16

	n = &detector{
		root:  nanowarp,
		nfft:  nfft,
		nbins: nbins,
		nbuf:  nbuf,
		nch:   nch,
		hop:   nbuf / olap,
		fs:    fs,
	}
	makeslices(&n.a, nbins, nfft, nch, 0)

	niemitalo(n.a.Wf)
	copy(n.a.Wr, n.a.Wf)
	slices.Reverse(n.a.Wr)

	n.fft = pffft.NewFFT(nfft)

	// Pre-generate mappings to avoid using expensive exp and log.
	n.bendtabl = make([]int, nbins)
	n.bendtabr = make([]int, nbins)
	for i := range nbins {
		n.bendtabl[i] = int(bend(float64(i)-1, float64(nbins), sfscale, 1))
		n.bendtabr[i] = int(math.Ceil(bend(float64(i)+1, float64(nbins), sfscale, 1)))
	}

	tsa := int(onsetevery) * n.fs / 1000
	n.m = mediatorNew[float64, bang](tsa+1, tsa+1, 1)

	return
}

func (n *detector) noveltyCurveProcess(ar dspio.GrainSeeker, aw dspio.SignalWriter) (err error) {
	// if gr, ok := ar.(*dspio.GrainReader); ok && gr.Hop != gr.N() {
	// 	panic(`onsetFunctionWriter: non-overlapping reader required`)
	// }
	// gr := dspio.NewOfflineGrainReader(n.nfft, n.hop, ar)
	gw := dspio.NewOfflineOfflineGrainWriter(n.nfft, n.hop, aw)
	gs := make([][]float64, n.nch)
	for ch := range gs {
		gs[ch] = make([]float64, n.nfft)
	}

	fr := make([]float64, n.nbuf)
	fl := make([]float64, n.nbuf)
	i := int64(0)
	for {
		n.root.seekmux.Lock()
		err = ar.GrainSeek(nil, i, gs)
		n.root.seekmux.Unlock()

		i += int64(n.hop)
		if err != nil {
			if err == io.EOF {
				return nil
			}
			return err
		}

		c := n.superflux(gs)

		fill(fl, c)
		mul(fl, n.a.Wr)
		_, err = gw.SignalWrite(nil, [][]float64{fl, fr})
		if err != nil {
			return err
		}
	}
	// This function is expected to exit when io.EOF is encountered.
}

func (n *detector) dilatePeakSelectProcess(ar dspio.SignalReader, aw dspio.SignalWriter, ons chan Onset) (err error) {
	if gr, ok := ar.(*dspio.GrainReader); ok && gr.Hop != gr.N() {
		panic(`onsetFunctionWriter: non-overlapping reader required`)
	}
	step := int(float64(n.m.maxN)) | 1 + 1
	hop := step / 2
	gr := dspio.NewOfflineGrainReader(step, hop, ar)
	var gw *dspio.GrainWriter
	if aw != nil {
		gw = dspio.NewOfflineOfflineGrainWriter(step, hop, aw)
	}
	gs := make([][]float64, 2)
	for ch := range gs {
		gs[ch] = make([]float64, step)
	}

	n.m.Reset(step)
	track := 0
	cooldown := 0
	if ons != nil {
		defer close(ons)
	}
	for {
		_, err := gr.SignalRead(nil, gs)
		if err != nil {
			if err == io.EOF {
				err = nil
			}
			return err
		}

		for i := range gs[0][step/2:] {
			// Center-windowed dilation
			//
			// If process2 (commit 712856d7 and before) was reading ahead like here,
			// the result of that process would be identical to this.
			gs[1][i], _ = n.m.Filt(gs[0][i+step/2], bang{})
			if gs[1][i] == gs[0][i] && track+i-cooldown > step/2 && ons != nil {
				ons <- Onset{I: float64(track + i), Power: gs[1][i]}
				cooldown = track + i
			}
		}

		track += hop

		if aw != nil {
			_, err = gw.SignalWrite(nil, [][]float64{gs[1], gs[0]})
			if err != nil {
				if err == io.EOF {
					err = nil
				}
				return err
			}
		}
	}
	// This function is expected to exit when io.EOF is encountered.
}

// superflux calculates an approximation of Superflux onset detection function for a
// given grain.
//
// See Böck, S., & Widmer, G. (2013, September). Maximum filter vibrato suppression
// for onset detection. In Proc. of the 16th Int. Conf. on Digital Audio Effects
// (DAFx). Maynooth, Ireland (Sept 2013) (Vol. 7, p. 4). Citeseer.
//
// https://www.cp.jku.at/research/papers/Boeck_Widmer_DAFx_2013.pdf
func (n *detector) superflux(ingrain [][]float64) (s float64) {
	a := &n.a

	enfft := func(x []complex128, w, grain []float64) {
		clear(a.S)
		copy(a.S, grain)
		mul(a.S, w)
		n.fft.Coefficients(x, a.S)
	}

	for ch := range n.nch {
		enfft(a.L[ch], a.Wf, ingrain[ch])
	}

	for w := range a.L[0] {
		a.X[w] = 0
		a.Y[w] = 0
		for ch := range n.nch {
			a.X[w] += cmplx.Abs(a.L[ch][w])
			a.Y[w] += cmplx.Abs(a.PL[ch][w])
		}
	}

	binget(a.X, a.A, n.bendtabl, n.bendtabr)
	binfilt(a.Y, a.B, n.bendtabl, n.bendtabr)

	for n := range sfscale {
		a.N[n] = bitsafe(max(0, a.A[n]/a.B[n]))
	}

	for ch := range n.nch {
		copy(a.PL[ch], a.L[ch])
	}

	return sum(a.N)
}

func binfilt(mag, logram []float64, l, r []int) {
	for i := range sfscale {
		l, r := l[i], r[i]
		logram[i] = slices.Max(mag[l:min(len(mag)-1, r)])
		// logram[i] *= float64(l) / float64(len(mag))
	}
}

func binget(mag, logram []float64, l, r []int) {
	for i := range sfscale {
		l, r := l[i], min(len(mag)-1, r[i])
		logram[i] = sum(mag[l:r]) / float64(r-l)
		// logram[i] *= float64(l) / float64(len(mag))
	}
}
