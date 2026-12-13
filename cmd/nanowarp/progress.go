package main

import (
	"fmt"
	"math"
	"os"
	"time"

	"golang.org/x/exp/constraints"
	"golang.org/x/term"
)

type Progress struct {
	f            *os.File
	Prev         float64
	Start, Prevt time.Time
	fs           float64

	box      *boxfilt
	boxclock time.Time
	lastbox  time.Duration
}

var semi = []rune(" ▏▎▍▌▋▊▉█")

func startProgress(w *os.File, samplerate float64) *Progress {
	return &Progress{f: w, fs: samplerate, Start: time.Now(), box: boxfiltNew(5)}
}

func (p *Progress) Set(current, end float64) {
	n := current / end
	w, _, _ := term.GetSize(1)
	ew := w / 2
	fmt.Fprint(p.f, "\r")
	for range w {
		fmt.Fprint(p.f, " ")
	}
	i, f := math.Modf(n * float64(ew))
	fmt.Fprintf(p.f, "\r% 4.f%% ", n*100)
	for range int(i) {
		fmt.Fprint(p.f, string(semi[len(semi)-1]))
	}
	fmt.Fprint(p.f, string(semi[int(f*float64(len(semi)))]))
	for range ew - int(i) {
		fmt.Fprint(p.f, string(semi[0]))
	}

	now := time.Now()
	elapsed := now.Sub(p.Start)
	a := (current - p.Prev) / now.Sub(p.Prevt).Seconds()
	b := current / elapsed.Seconds()
	v := p.box.Filt(mix(a, b, unmix(0, end, current)))
	length := end / v * float64(time.Second)
	if now.After(p.boxclock.Add(1 * time.Second)) {
		p.lastbox = time.Duration(length).Round(time.Second)
		p.boxclock = now
	}
	if p.lastbox < 1*time.Second {
		fmt.Fprint(p.f, elapsed.Round(time.Second), `/...`)
	} else {
		fmt.Fprint(p.f, elapsed.Round(time.Second), `/`, p.lastbox)
	}

	p.Prev = current
	p.Prevt = now
}

// mix is a linear interpolation.
func mix[F constraints.Float](a, b, x F) F {
	return a*(1-x) + b*x
}

// unmix is a linear extrapolation.
func unmix[F constraints.Float](a, b, x F) F {
	if a == b {
		return a
	}
	return (x - a) / (b - a)
}
