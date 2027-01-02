package nanowarp

import (
	"context"
	"math"
	"sync"

	"github.com/neputevshina/nanowarp/dspio"
	"golang.org/x/sync/errgroup"
)

// Nanowarp is a time-scale modification algorithm.
type Nanowarp struct {
	fs, nch int

	warper   *warper
	detector *detector

	opts Options

	seekmux sync.Mutex
}

// Options contains configuration options for Nanowarp.
type Options struct {
	// Factory for custom FFT backend to use instead of default.
	// Can round nfft to the nearest supported by backend size.
	MakeFFT func(nfft int) Fourier `json:"-"`

	// Output scaled onsets only.
	Onsets bool

	// Set algorithm quality.
	//  -1: Use brute force approximation to PGHI. Less transparent, 5 times faster than priority queue
	//      and up to 2 times faster runtime.
	//  0:  Use both brute force and PGHI adaptively. Currently disabled and is equivalent to 1.
	//  1:  Use PGHI.
	Quality int

	// Enable phase resets.
	//  -2: Don't perform transient separation, output raw PVDR without phase resets.
	//  -1: Use original phase when not stretching.
	//      Introduces clicky artifacts but cleanest for transient-heavy material.
	//      Best numerical stability because of resets.
	//  0:  When not stretching, advance phase for harmonic components,
	//      use original phase otherwise.
	//      Very little to no artifacts, but noticeable slight loss in clarity.
	Resets int

	// Channel for receiving processing progress.
	//
	// If not nil, this channel will receive current input and output sample index
	// pair for every 5 seconds of output and at the start and end of processing.
	//
	// Nanowarp will close the channel after the end of processing.
	Progress chan<- Progress `json:"-"`

	Hyperparams
}

// Progress is a message containing the progress of an algorithm.
type Progress struct {
	Current float64
	End     float64
	Process string
}

// Hyperparams contains low-level configuration of a Nanowarp algorithm instance.
type Hyperparams struct {
	// Size of transient picking filter in milliseconds.
	// Minimum amount of time between two consecutive transient detections.
	PickingMs int `default:"200"`

	// If true, measure pooling size in output time, not in input time.
	//
	// I.e. scale the pooling size with the stretch coefficient.
	// Effective only for stretches, not shrinks, which are always scaled.
	//
	// DEPRECATED: Currently does not work, might be fixed in future versions.
	ScalePool bool

	// Minimum amount of frequency bins a trajectory must travel in
	// one frame to be destroyed.
	//
	// Lower values — more vibrato will be detected as transients.
	// On 1 only steady sinusoidal trajectories will be considered tonal.
	HighRidgeHeight int `default:"5"`

	// Minimum amount of time bins a trajectory must travel in total
	// to be considered tonal.
	//
	// Lower values — more tonal preservation and less transient clarity.
	// Higher values — more transient preservation and more interrupts.
	LongRidgeLength int `default:"8"`

	// Maximum radius of each detected tonal trajectory.
	// Limits vertical propagation of ridges' region of influence.
	//
	// Region of influence of a ridge is defined as a set of all linked arrow
	// chains starting from it and limited by sinks (bins that have no arrows exiting from it)
	// that are not ridges themselves.
	// Phase will never be reset at this number of bins around the ridge.
	//
	// Optimal value is related to the width of the main lobe of selected window function.
	// Nanowarp uses Kaiser window with α=3, main lobe radius of which (without oversampling) is 3.1641 bins.
	//
	// Higher values compromise transient quality over tonal quality.
	InfluenceRadius int `default:"2"`

	// Behavior of limiting of local group delay.
	// Fixes echo in time on large stretches and cleans up the sound on typical sizes.
	// Will make the sound thinner, but for some material this is preferrable.
	//
	// 0 fully disables it.
	// 1 expects that LGD is related to magnitude and shapes it accordingly.
	// 2 is a square root of 1.
	// 3 is a simple linear model.
	TriplicationFix int

	// Base window size in samples at 48000 Hz. The true value is corrected for input sample rate.
	//
	// Discriminates between bass and pulsation.
	// Lower values give more clarity at the cost of increasing lowest possible note.
	// The correct value tends to correspond to half of the frequency
	// of the lowest fundamental in the signal.
	//
	// Try values in range 3000–4096.
	BaseNFFT int `default:"3600"`

	// Length of a major transient in number of grains.
	// Limits the LGD spill at each phase reset.
	// At large values, most of the signal will be remained intact, but
	// timing issues will occur.
	// Please note that this setting is competing with PickingMs,
	// set it up accordingly.
	//
	// Maximum practical amount is [WarperOverlap], minimum practical is about third of it.
	TransientLength int `default:"6"`
}

// Envelopes are curves, controlling some time-varying parameters of the algorithm.
//
// Each envelope can be nil and Nanowarp will skip this part of the process or
// use default values for them.
type Envelopes struct {
	// Pitch change.
	Pitch *Envelope

	// Formant shift in semitones.
	// At 0 no formant shift occurs.
	Formant *Envelope

	// Amount of simplification of magnitude spectrum for formant shift.
	// This parameter is inverse of one called “envelope” in some algorithms and
	// similar to one called “fundamental”.
	//
	// Valid range is integers from 3 to 450.
	// If outside of this range value is clamped.
	// If nil default value is assumed to be 15.
	Sparsity *Envelope
}

// DefaultOptions returns an [Options] object initialized to defaults.
func DefaultOptions() (opts Options) {
	structinit(&opts)
	structinit(&opts.Hyperparams)
	return opts
}

// New creates a new time-scale modification process object.
func New(samplerate int, channels int, options Options) (n *Nanowarp) {
	n = &Nanowarp{
		opts: options,
		fs:   samplerate,
		nch:  channels,
	}

	if n.opts.MakeFFT == nil {
		n.opts.MakeFFT = makefft
	}
	scale := func(x float64) int {
		e := int(math.Ceil(x * float64(samplerate) / 48000))
		e = e + (WarperOverlap-e%WarperOverlap)%WarperOverlap // Quantize by warper overlap.
		return e
	}

	n.warper = warperNew(scale(float64(n.opts.BaseNFFT)), 2, channels, n)
	n.detector = detectorNew(scale(1024), samplerate, channels, n.opts.PickingMs, n)

	return
}

// Lengther returns the size of the underlying stream in amount
// of multichannel samples.
type Lengther interface {
	Length() int
}

// Process pefrorms the time-scale modification of r and writes the result to w.
//
// TODO An example of pitch envelope for a 3000-sample signal is:
//
//	[]nanowarp.Breakpoint{
//		nanowarp.Bp(0, +12),
//		nanowarp.Bp(1000, +1),
//		nanowarp.Bp(2000, -2),
//		nanowarp.Bp(3000, 0)}
func (n *Nanowarp) Process(ctx context.Context, r dspio.GrainSeeker, w dspio.SignalWriter, phasor *Phasor, nvl Envelopes) error {
	_, err := n.projectProcess(ctx, "process", r, w, phasor, &nvl, false)
	return err
}

// Project detects transients in a stream and returns a rescaled to the original length stretch coefficient
// envelope plan.
func (n *Nanowarp) Project(ctx context.Context, r dspio.GrainSeeker, phasor *Phasor, nvl Envelopes, outputTimescale bool) (coeffs *Envelope, err error) {
	return n.projectProcess(ctx, "project", r, nil, phasor, &nvl, outputTimescale)
}

func (n *Nanowarp) projectProcess(ctx context.Context, method string, r dspio.GrainSeeker, w dspio.SignalWriter,
	phasor *Phasor, nvls *Envelopes, outputTimescale bool) (coeffs *Envelope, err error) {
	noresamp := nvls.Pitch == nil
	var resamp *Phasor
	if !noresamp {
		resamp = n.integratePitch(nvls.Pitch)
	}

	po, pi := dspio.GoPipe(2)
	po1, pi1 := dspio.GoPipe(r.NchRead())
	wg, _ := errgroup.WithContext(ctx)
	onsc := make(chan Onset)
	phsc := make(chan Phasorpoint)

	var ww dspio.SignalWriter = pi1
	if noresamp {
		ww = w
	}

	if n.opts.Resets == -2 {
		wg.Go(func() error {
			n.unwarpedPhasorStream(phasor, resamp, phsc)
			return nil
		})
	} else {
		wg.Go(func() error {
			defer pi.Close()
			return n.detector.noveltyCurveProcess(ctx, r, pi)
		})
		wg.Go(func() error {
			return n.detector.dilatePeakSelectProcess(ctx, po, nil, onsc)
		})
		wg.Go(func() error {
			n.bendPhasorStream(phasor, resamp, phsc, onsc)
			return nil
		})
	}
	switch method {
	case `process`:
		wg.Go(func() error {
			grw := dspio.NewRegularToOfflineGrainWriter(n.warper.nbuf, n.warper.hop, ww)
			n.warper.process(ctx, r, grw, phsc, resamp, resamp.elems[len(resamp.elems)-1].I, nvls)
			pi1.Close() // Useless if noresamp, closes ww if not.
			return nil
		})
		if !noresamp {
			wg.Go(func() error {
				return resampleProcess(ctx, po1, w, resamp)
			})
		}
	case `project`:
		wg.Go(func() error {
			bps := []Breakpoint{}
			php := []Phasorpoint{}
			for p := range phsc {
				php = append(php, p)
			}
			ph, err := NewPhasor(php)
			if err != nil {
				panic(err)
			}
			ph.Mutate(func(p []Phasorpoint) []Phasorpoint {
				for _, e := range p {
					if outputTimescale {
						bps = append(bps, Bp(e.J, ph.Dy(e.J+1)))
					} else {
						bps = append(bps, Bp(e.I, ph.Dy(e.J+1)))
					}
				}
				return p
			})
			coeffs, _ = NewEnvelope(bps)
			return nil
		})
	}
	err = wg.Wait()
	return
}

// Fourier describes a generic real-valued Discrete Fourier Transform algorithm.
//
// It is based on gonum.org/v1/gonum/dsp/fourier package.
type Fourier interface {
	Coefficients(dst []complex128, seq []float64) []complex128
	Sequence(dst []float64, coeff []complex128) []float64
	Len() int
}

// bodgeScanner is a two-ended pipe for converting sequentially read
// buffer to a seeked one.
type bodgeScanner struct {
	orig   dspio.SignalReader
	dp, wp *pipea

	start, end int64

	bufochop int
	bufo     [][]float64
	knife    [][]float64

	mux sync.Mutex
}

type pipea struct {
	s *bodgeScanner
}

func len64[T any](s []T) int64 { return int64(len(s)) }

func (p *pipea) GrainSeek(prr error, offset int64, out [][]float64) error {
	// nch := p.NchRead()
	// Accumulate if free.
	if offset+len64(out[0]) > p.s.end {
		// for ch := range nch {
		// 	copy(p.s.bufo[ch], p.s.bufo[ch][p.s.end:])
		// 	// p.s.knife =
		// }
		p.s.orig.SignalRead(nil, p.s.bufo)
		p.s.end = len64(p.s.bufo[0])
	}

	return nil
}

func (p *pipea) NchRead() int { return p.s.orig.NchRead() }
