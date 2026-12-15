package nanowarp

import (
	"math"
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
		var j, dx float64
		oj := old.SampleI(i)
		if ppitch != nil {
			j = ppitch.SampleJ(oj)
			dx = old.Dy(oj) * ppitch.Dy(j)
		} else {
			j = oj
			dx = old.Dy(oj)
		}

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
