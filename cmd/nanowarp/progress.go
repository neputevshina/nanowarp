package main

import (
	"fmt"
	"math"
	"os"
	"time"

	"golang.org/x/term"
)

type Progress struct {
	f            *os.File
	Prev         float64
	Start, Prevt time.Time
	fs           float64

	box *boxfilt
}

var semi = []rune(" ▏▎▍▌▋▊▉█")

func startProgress(w *os.File, samplerate float64) *Progress {
	return &Progress{f: w, fs: samplerate, Start: time.Now(), box: boxfiltNew(10)}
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
	v := (current - p.Prev) / now.Sub(p.Prevt).Seconds()
	length := end / v * float64(time.Second)
	fmt.Fprint(p.f, elapsed.Round(time.Second), `/`, time.Duration(p.box.Filt(length)).Round(time.Second))

	p.Prev = current
	p.Prevt = now
}
