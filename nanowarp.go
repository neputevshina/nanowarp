package nanowarp

import (
	"math"
	"slices"
	"sync"

	"github.com/neputevshina/nanowarp/dspio"
)

// Nanowarp is a time-scale modification algorithm.
type Nanowarp struct {
	fs, nch int

	warper   *warper
	detector *detector

	opts      Options
	stretch   float64
	semitones float64
}

// Options contains configuration options for Nanowarp.
type Options struct {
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

	HarshFrames  int // Number of noisy frames for which -q=-1 was used to date.
	SmoothFrames int // Number of smoother frames for which -q=+1 was used to date.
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
	// -1 fully disables it.
	// 0 fully disables it too.
	// 1 forces limiting only for anti-causal displacement.
	// 2 forces limiting for all displacement.
	// 3 same as 2 but for coefficients greater than 4.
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

// New creates a new time-scale modification process object.
func New(samplerate int, channels int, opts Options) (n *Nanowarp) {
	structinit(&opts)
	structinit(&opts.Hyperparams)
	n = new(channels, samplerate, &opts)
	n.opts = opts

	return
}

func new(channels int, samplerate int, opts *Options) (n *Nanowarp) {
	// TODO Fixed absolute bandwidth through zero-padding.
	// Hint: nbuf is already there.
	// TODO Find optimal bandwidths.
	n = &Nanowarp{}
	n.fs = samplerate
	n.nch = channels
	scale := func(x float64) int {
		e := int(math.Ceil(x * float64(samplerate) / 48000))
		e = e + (WarperOverlap-e%WarperOverlap)%WarperOverlap // Quantize by warper overlap.
		return e
	}

	n.warper = warperNew(scale(float64(opts.BaseNFFT)), 2, channels, n)
	n.detector = detectorNew(scale(1024), samplerate, channels, opts.PickingMs)

	return
}

// Lengther returns the size of the underlying stream in amount
// of multichannel samples.
type Lengther interface {
	Length() int
}

// Process pefrorms the time-scale modification of r and writes the result to w.
func (n *Nanowarp) Process(r dspio.GrainReadSeeker, w dspio.SignalWriter, nominal *Phasor, pitch *Envelope) {
	phasor := nominal
	if n.opts.Resets > -2 {
		po, pi := dspio.GoPipe(2)
		wg := sync.WaitGroup{}
		wg.Add(3)
		sam := make([]Onset, 0)
		onsc := make(chan Onset)
		go func() {
			defer wg.Done()
			err := n.detector.noveltyCurveProcess(r, pi)
			if err != nil {
				panic(err)
			}
			pi.Close()
		}()
		go func() {
			defer wg.Done()
			err := n.detector.dilatePeakSelectProcess(po, nil, onsc)
			if err != nil {
				panic(err)
			}
		}()
		go func() {
			filelen := 0.

			l, ok := r.(Lengther)
			if ok {
				filelen = float64(l.Length())
			}

			defer wg.Done()
			for o := range onsc {
				if n.opts.Progress != nil {
					if !ok {
						filelen = o.I
					}
					n.opts.Progress <- Progress{
						Current: o.I,
						End:     filelen,
						Process: "Analysis",
					}
				}
				sam = append(sam, o)
			}
		}()
		wg.Wait()

		c := phasor.Clone()
		n.bendPhasor(phasor, c, sam, pitch)

		phasor = c
	}

	grw := dspio.NewRegularToOfflineGrainWriter(n.warper.nbuf, n.warper.hop, w)
	n.warper.process(r, grw, phasor, nominal, pitch)
}

// Project detects transients in a stream and returns a rescaled to the original length stretch coefficient
// envelope plan.
func (n *Nanowarp) Project(r dspio.GrainReadSeeker, nominal *Phasor, pitch *Envelope, outputTimescale bool) (coeffs *Envelope) {
	phasor := nominal
	if n.opts.Resets > -2 {
		po, pi := dspio.GoPipe(2)
		wg := sync.WaitGroup{}
		wg.Add(3)
		sam := make([]Onset, 0)
		onsc := make(chan Onset)
		go func() {
			defer wg.Done()
			err := n.detector.noveltyCurveProcess(r, pi)
			if err != nil {
				panic(err)
			}
			pi.Close()
		}()
		go func() {
			defer wg.Done()
			err := n.detector.dilatePeakSelectProcess(po, nil, onsc)
			if err != nil {
				panic(err)
			}
		}()
		go func() {
			filelen := 0.

			l, ok := r.(Lengther)
			if ok {
				filelen = float64(l.Length())
			}

			defer wg.Done()
			for o := range onsc {
				if n.opts.Progress != nil {
					if !ok {
						filelen = o.I
					}
					n.opts.Progress <- Progress{
						Current: o.I,
						End:     filelen,
						Process: "Analysis",
					}
				}
				sam = append(sam, o)
			}
		}()
		wg.Wait()

		c := phasor.Clone()
		n.bendPhasor(phasor, c, sam, pitch)

		phasor = c
	}

	bps := []Breakpoint{}
	phasor.Mutate(func(p []Phasorpoint) []Phasorpoint {
		for _, e := range p {
			if outputTimescale {
				bps = append(bps, Bp(e.J, phasor.Dy(e.J+1)))
			} else {
				bps = append(bps, Bp(e.I, phasor.Dy(e.J+1)))
			}
		}
		return p
	})
	coeffs, _ = NewEnvelope(bps)
	return
}

func (n *Nanowarp) bendPhasor(old, new *Phasor, onsets []Onset, pitch *Envelope) {
	tsa := n.warper.hop * n.opts.TransientLength
	for k := 0; k < len(onsets)-1; k++ {
		a := onsets[k]
		b := onsets[k+1]
		j, _ := old.Sample(b.I)
		sa := old.Dx(j)
		tsa := float64(tsa)
		if sa < 1 {
			hop := float64(n.warper.hop)
			x, _ := math.Modf(tsa * sa / hop)
			tsa = max(x, 1) * hop
		}
		if b.I-a.I < tsa/sa {
			// Leave only louder one
			if a.Power > b.Power {
				onsets[k] = a
			}
			copy(onsets[k:], onsets[k+1:])
			onsets = onsets[:len(onsets)-1]
			k--
		}
	}
	for k := 0; k < len(onsets)-1; k++ {
		// TODO: Support non-monotonic phasors.
		//	 Bend onset phasor with initial phasor.
		i := onsets[k].I
		r := float64(tsa / 2)
		j, _ := old.Sample(i)
		if old.Dx(i) < 1 {
			hop := float64(n.warper.hop)
			x, _ := math.Modf(r * old.Dx(i) / hop)
			r = max(x, 1) * hop
		}
		sr := r
		if pitch != nil {
			sr = r * twelveedo(pitch.Sample(j)) // Scale the resampled speed
		}
		a, b := new.Between(i-r), new.Between(i+r)
		new.Mutate(func(f []Phasorpoint) []Phasorpoint {
			if a != b {
				f = slices.Delete(f, a, b)
			}
			f = slices.Insert(f, a+1, []Phasorpoint{{I: i - r, J: j - sr, reset: true}, {I: i + r, J: j + sr}}...)
			return f
		})
	}
}
