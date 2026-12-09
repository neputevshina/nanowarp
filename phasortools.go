package nanowarp

import (
	"math"
	"slices"
)

func (n *Nanowarp) pitchPhasor(pitch *Envelope) *Phasor {
	i := 0.
	pps := []Phasorpoint{Pp(0, 0)}
	p := pitch.elems
	for n := range p[1:] {
		j := p[n+1].J
		i += (j - p[n].J) * twelveedo(p[n].V)
		pps = append(pps, Pp(j, i))
	}
	ph, _ := NewPhasor(pps)
	return ph
}

func (n *Nanowarp) bendPhasor(old, ppitch, new *Phasor, onsets []Onset, epitch *Envelope) {
	tsa := n.warper.hop * n.opts.TransientLength
	for k := 0; k < len(onsets)-1; k++ {
		a := onsets[k]
		b := onsets[k+1]
		j := old.SampleI(b.I)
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

		// Apply pitch phasor through speed phasor so result
		// is stretched with consideration of pitch.
		// It will be counteracted in resampler after the warp.
		oi := old.SampleI(i)
		j := ppitch.SampleJ(oi)
		dx := old.Dx(oi) * ppitch.Dy(j)

		if dx < 1 {
			hop := float64(n.warper.hop)
			x, _ := math.Modf(r * dx / hop)
			r = max(x, 1) * hop
		}
		sr := r
		// if pitch != nil {
		// 	sr = r * twelveedo(epitch.Sample(j)) // Scale the resampled speed
		// }
		a, b := new.BetweenI(i-r), new.BetweenI(i+r)
		new.Mutate(func(f []Phasorpoint) []Phasorpoint {
			if a != b {
				f = slices.Delete(f, a, b)
			}
			f = slices.Insert(f, a+1, []Phasorpoint{{I: i - r, J: j - sr, reset: true}, {I: i + r, J: j + sr}}...)
			return f
		})
	}
	new.Mutate(func(f []Phasorpoint) []Phasorpoint {
		f[len(f)-1].J = ppitch.elems[len(ppitch.elems)-1].I
		return f
	})
}
