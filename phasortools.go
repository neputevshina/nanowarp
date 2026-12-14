package nanowarp

import (
	"math"
	"slices"
)

func (n *Nanowarp) integratePitch(pitch *Envelope) *Phasor {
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

func (n *Nanowarp) bendPhasor(old, ppitch, new *Phasor, onsets []Onset) {
	tsa := n.warper.hop * n.opts.TransientLength
	for k := 1; k < len(onsets); k++ {
		{
			a := onsets[k-1]
			b := onsets[k]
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
				if b.Power > a.Power {
					onsets[k-1] = b
				}
				copy(onsets[k-1:], onsets[k:])
				onsets = onsets[:len(onsets)-1]
				k--
			}
		}

		// TODO: Support non-monotonic phasors.
		//	 Bend onset phasor with initial phasor.
		i := onsets[k-1].I
		r := float64(tsa / 2)

		// Apply pitch phasor through speed phasor so result
		// is stretched with consideration of pitch.
		// It will be counteracted in resampler after the warp.
		oj := old.SampleI(i)
		j := ppitch.SampleJ(oj)
		dx := old.Dy(oj) * ppitch.Dy(j)

		if dx < 1 {
			hop := float64(n.warper.hop)
			x, _ := math.Modf(r * dx / hop)
			r = max(x, 1) * hop
		}
		a, b := new.BetweenI(i-r), new.BetweenI(i+r) // SUS
		new.Mutate(func(f []Phasorpoint) []Phasorpoint {
			if a != b {
				f = slices.Delete(f, a, b)
			}
			f = slices.Insert(f, a+1, []Phasorpoint{{I: i - r, J: j - r, reset: true}, {I: i + r, J: j + r}}...)
			return f
		})
	}
	new.Mutate(func(f []Phasorpoint) []Phasorpoint {
		f[len(f)-1].J = ppitch.elems[len(ppitch.elems)-1].I
		return f
	})
}

func (n *Nanowarp) bendPhasorStream(old, ppitch *Phasor, new chan Phasorpoint, onsets chan Onset) {
	tsa := n.warper.hop * n.opts.TransientLength
	a := <-onsets
	for b := range onsets {
		{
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
					b = a
				}
			}
		}

		// TODO: Support non-monotonic phasors.
		//	 Bend onset phasor with initial phasor.
		i := b.I
		r := float64(tsa / 2)

		// Apply pitch phasor through speed phasor so result
		// is stretched with consideration of pitch.
		// It will be counteracted in resampler after the warp.
		oj := old.SampleI(i)
		j := ppitch.SampleJ(oj)
		dx := old.Dy(oj) * ppitch.Dy(j)

		if dx < 1 {
			hop := float64(n.warper.hop)
			x, _ := math.Modf(r * dx / hop)
			r = max(x, 1) * hop
		}

		// FIXME Losing phasor's points in between onsets.
		new <- Phasorpoint{I: i - r, J: j - r, reset: true}
		new <- Phasorpoint{I: i + r, J: j + r}
		a = b
	}
	new <- Phasorpoint{I: a.I + float64(tsa/2), J: ppitch.elems[len(ppitch.elems)-1].I}
	close(new)
}
