package nanowarp

import "math"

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
	tsa := float64(n.warper.hop * n.opts.TransientLength)
	hop := float64(n.warper.hop)
	q := func(speed float64) float64 {
		if speed < 1 {
			x := float64(n.opts.TransientLength) * speed
			return max(math.Trunc(x), 1) * hop
		}
		return tsa
	}

	prevjpr := 0.
	for b := range onsets {
		// TODO: Support non-monotonic phasors.
		//	 Bend onset phasor with initial phasor.
		i := b.I

		// Apply pitch phasor through speed phasor so result
		// is stretched with consideration of pitch.
		// It will be counteracted in the resampler after the warp.
		var j, dx float64
		oj := old.SampleI(i)
		if ppitch != nil {
			j = ppitch.SampleJ(oj)
			dx = old.Dy(oj) * ppitch.Dy(j)
		} else {
			j = oj
			dx = old.Dy(oj)
		}

		r := q(dx) / 2
		if j-r*2 < prevjpr {
			// Drop an overlapping transient.
			// TODO Lookahead because we need to remove loudest of two if it doesn't fit.
			//	Or bring Hyperparams.ScalePool back and always set it to true for shrinks.
			continue
		}
		prevjpr = j + r*2

		// FIXME Losing phasor's points in between onsets.
		new <- Phasorpoint{I: i - r, J: j - r, reset: true}
		new <- Phasorpoint{I: i + r, J: j + r}
	}
	new <- Phasorpoint{I: old.elems[len(old.elems)-1].I, J: ppitch.elems[len(ppitch.elems)-1].I}
	close(new)
}

func (n *Nanowarp) unwarpedPhasorStream(old, ppitch *Phasor, new chan Phasorpoint) {
	for _, p := range old.elems {
		// Same as in bendPhasorStream, but without transients.
		var j float64
		oj := old.SampleI(p.I)
		if ppitch != nil {
			j = ppitch.SampleJ(oj)
		} else {
			j = oj
		}

		new <- Phasorpoint{I: p.I, J: j}
	}
	close(new)
}
