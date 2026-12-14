package dspio

import (
	"fmt"
	"io"
)

type GrainReader struct {
	// Hop is the read advance in samples.
	//
	// Can be freely changed outside as long as it is
	// less than value returned by [GrainReader.N] and
	// is the same as in the corresponding [GrainWriter].
	Hop       int
	n         int
	nch       int
	inbuss    [][]float64
	slicebuss [][]float64
	r         SignalReader
	offline   bool
	primed    bool
}

// NewGrainReader constructs a new real-time grain reader.
//
// The output latency in a resulting uniform GrainReader/GrainWriter system is equal
// to nfft and it will be reflected in the output sample stream.
// If you need a non-uniform reader for offline processing without the need
// to manually compensate latency, use [NewOfflineGrainReader].
func NewGrainReader(nfft, hop int, r SignalReader) (g *GrainReader) {
	return newGrainReader(nfft, hop, r, false)
}

// NewOfflineGrainReader constructs a new grain reader for offline use.
//
// NOTE: It MUST be paired with an offline GrainWriter.
func NewOfflineGrainReader(nfft, hop int, r SignalReader) (g *GrainReader) {
	return newGrainReader(nfft, hop, r, true)
}

func newGrainReader(nfft, hop int, r SignalReader, offline bool) (g *GrainReader) {
	nch := r.NchRead()
	g = &GrainReader{
		Hop:       hop,
		n:         nfft,
		nch:       nch,
		inbuss:    make([][]float64, nch),
		slicebuss: make([][]float64, nch),
		r:         r,
		offline:   offline}
	for ch := range nch {
		g.inbuss[ch] = make([]float64, nfft)
	}
	return
}

// N returns the grain size of the reader in samples.
func (r *GrainReader) N() int { return r.n }

func (r *GrainReader) Offline() bool { return r.offline }

// SignalRead reads the next overlapped grain from input.
// It returns the amount of samples actually read from the input (at least r.Hop),
// but fills the grain with r.N()-r.Hop previous samples.
//
// SignalRead expects grain[ch] for every ch to contain at least nfft samples.
func (r *GrainReader) SignalRead(prr error, grain [][]float64) (n int, err error) {
	if prr != nil {
		return 0, prr
	}
	if len(grain) != r.nch {
		panic(fmt.Errorf(`different number of channels: expected %d, got %d`, r.nch, len(grain)))
	}
	fillStart := r.n - r.Hop
	if r.offline && !r.primed {
		fillStart = 0
		r.primed = true
	} else {
		for ch := range r.inbuss {
			copy(r.inbuss[ch], r.inbuss[ch][r.Hop:])
		}
	}
	s := 0
	for s < r.n-fillStart {
		for ch := range r.slicebuss {
			r.slicebuss[ch] = r.inbuss[ch][fillStart:][s:]
		}
		n, err = r.r.SignalRead(nil, r.slicebuss)
		if err != nil {
			return s, err
		}
		s += n
	}
	for ch := range r.inbuss {
		copy(grain[ch], r.inbuss[ch])
	}
	return s, nil
}

// NchRead returns the minimum expected by the reader number of channels in the input buffer of a SignalRead call.
func (r *GrainReader) NchRead() int { return r.nch }

var _ SignalReader = &GrainReader{}

type GrainWriter struct {
	// Hop is the write advance in samples.
	//
	// Can be freely changed outside as long as it is
	// less than value returned by [GrainWriter.N] and
	// is the same as in the corresponding [GrainReader].
	Hop       int
	n         int
	nch       int
	outbuss   [][]float64
	slicebuss [][]float64
	w         SignalWriter
	offline   int
	c         int
}

// NewGrainWriter constructs an overlap-add grain writer.
func NewGrainWriter(nfft, hop int, w SignalWriter) (g *GrainWriter) {
	return newGrainWriter(nfft, hop, w, 0)
}

// NewOfflineOfflineGrainWriter constructs an offline overlap-add GrainWriter for corresponding offline GrainReader.
func NewOfflineOfflineGrainWriter(nfft, hop int, w SignalWriter) (g *GrainWriter) {
	return newGrainWriter(nfft, hop, w, 1)
}

// NewRegularToOfflineGrainWriter constructs an offline overlap-add GrainWriter for non-paired GrainReader.
func NewRegularToOfflineGrainWriter(nfft, hop int, w SignalWriter) (g *GrainWriter) {
	return newGrainWriter(nfft, hop, w, 2)
}

func newGrainWriter(nfft, hop int, w SignalWriter, offline int) (g *GrainWriter) {
	nch := w.NchWrite()
	g = &GrainWriter{
		Hop:       hop,
		n:         nfft,
		nch:       nch,
		outbuss:   make([][]float64, nch),
		slicebuss: make([][]float64, nch),
		w:         w,
		offline:   offline}
	switch offline {
	case 1:
		g.c = -hop
	case 2:
		g.c = -nfft - hop
	}
	for ch := range nch {
		g.outbuss[ch] = make([]float64, nfft*3)
	}
	return
}

// N returns the grain size of this writer in samples.
func (w *GrainWriter) N() int { return w.n }

func (r *GrainWriter) Offline() int { return r.offline }

// SignalWrite writes the next overlap-added grain to the output.
// It returns the amount of samples written to the output (at least r.Hop),
// but adds the whole buffer to the accumulator, so data in grain is expected to be
// different each time.
//
// In offline mode first nfft+Hop samples are skipped.
//
// SignalWrite takes no more than nfft samples from each channel of grain.
func (w *GrainWriter) SignalWrite(prr error, grain [][]float64) (n int, err error) {
	if prr != nil {
		return 0, prr
	}
	if len(grain) != w.nch {
		panic(fmt.Errorf(`different number of channels: expected %d, got %d`, w.nch, len(grain)))
	}
	for ch := range w.outbuss {
		add(w.outbuss[ch][w.Hop:], grain[ch])
	}

	s := 0
	if w.offline > 0 && w.c < 0 {
		w.c += w.Hop
		s = w.Hop
	} else {
		for s < w.Hop {
			for ch := range w.slicebuss {
				w.slicebuss[ch] = w.outbuss[ch][:w.Hop][s:]
			}
			n, err = w.w.SignalWrite(nil, w.slicebuss)
			if err != nil {
				return s, err
			}
			s += n
		}
	}

	for ch := range w.outbuss {
		// Note that len(w.outbuss[ch]) == nfft*3.
		// Even if w.Hop is equal to nfft, which is the maximum allowable hop size,
		// we still have the rest of the buffer padded with zeros.
		//
		// For typical grain sizes and channel configurations (nfft ∈ [256:16384],
		// stereo) the 1.5x—3x memory overhead is not significant with modern RAM sizes.
		// In most cases grain size will be in range from 512 (cross-synthesis, onset detection)
		// to 4096 (phase vocoder-based pitch change/time scaling).
		// The most probable reason for worst case is either linear-phase EQ or
		// spectrum visualization, both of which are generally operations that are not
		// composed with other processes in a pipeline, so overhead won't scale.
		copy(w.outbuss[ch], w.outbuss[ch][w.Hop:])
	}
	return s, nil
}

// NchWrite returns the minimum expected by the writer number of channels in the input buffer of a SignalWrite call.
func (w *GrainWriter) NchWrite() int { return w.nch }

var _ SignalWriter = &GrainWriter{}

// GrainSeeker allows to read a grain of size number of multichannel samples
// from the input at the given left-aligned offset from the start of the input.
// Left-aligned means that offset corresponds to index 0 of the grain.
//
// Reading before the start of the stream is allowed as long as negative offset is
// greater or equal to negative grain size.
// Reading at the end of the stream (offset == len(stream)) results in EOF.
type GrainSeeker interface {
	NchRead() int
	GrainSeek(prr error, offset int64, out [][]float64) error
	// Why not (newoffset int64, err error)?
	//
	// Grain reading is either always done with some constant overlap
	// like in FFT, or with the phase ramp signal, directly corresponding
	// to the index of read sample, like in grain synthesis or
	// time scale modification.
	// Both of these patterns of usage don't need the returned newoffset value.
}

// GrainReadSeeker implements both SignalReader and GrainSeeker
type GrainReadSeeker interface {
	SignalReader
	GrainSeeker
}

func MonotonicGrainSeeker(r SignalReader) GrainSeeker {
	return &monotonicGrainSeeker{
		r:     r,
		tmp:   make2(r.NchRead(), 32000),
		lead:  make2(r.NchRead(), 32000),
		knife: make([][]float64, r.NchRead()),
		first: true,
	}
}

type monotonicGrainSeeker struct {
	r                   SignalReader
	level, start, ended int64
	tmp                 [][]float64
	knife               [][]float64
	lead                [][]float64
	first               bool
}

func (s *monotonicGrainSeeker) NchRead() int { return s.r.NchRead() }

func (m *monotonicGrainSeeker) GrainSeek(prr error, offset int64, buf [][]float64) (err error) {
	// CHANGED API, NOT TESTED
	// COMMIT c688733785b90126e122b6a3bf88bb2fb47bd467
	nch := m.r.NchRead()

	if prr != nil {
		return prr
	}
	size := len(buf[0])
	if size > len(m.tmp[0]) {
		for ch := range m.tmp {
			m.tmp[ch] = append(m.tmp[ch], make([]float64, size-len(m.tmp[0]))...)
		}
	}
	if size > len(m.lead[0]) {
		for ch := range m.lead {
			m.lead[ch] = append(m.lead[ch], make([]float64, size-len(m.lead[0]))...)
		}
	}

	// if offset < m.pos {
	// 	panic(fmt.Errorf(`non-monotonic read: %d < %d (which is previous read)`, offset, m.pos))
	// }

	refill := false
	intmp := max(0, int(offset-m.start))
	// println(m.level, m.start, m.ended)
	// println(offset, intmp, len(m.tmp[0][intmp:]), len(buf[0]))
	if m.first {
		m.first = false
		refill = true
	} else if len(m.tmp[0][intmp:]) < size {
		for ch := range nch {
			copy(m.tmp[ch], m.tmp[ch][intmp:]) // =: n
		}
		m.start = offset
		m.level = int64(len(m.tmp[0]) - intmp) // == n
		refill = true
	}
	if refill {
		if m.ended == 0 {
			for ch := range nch {
				m.knife[ch] = m.tmp[ch][m.level:]
			}
			n, err := m.r.SignalRead(nil, m.knife)
			if n == 0 {
				return io.ErrNoProgress
			}
			if err == io.EOF {
				m.ended = m.level + int64(n)
			} else if err != nil {
				return err
			}
		} else if offset >= m.ended {
			err = io.EOF
			return
		}
	}

	if offset < 0 {
		for ch := range nch {
			copy(m.lead[ch][-min(0, offset):], m.tmp[ch][max(0, int(offset-m.start)):])
			copy(buf[ch], m.lead[ch])
		}
		return nil
	} else {
		for ch := range nch {
			m.knife[ch] = m.tmp[ch][max(0, int(offset-m.start)):]
			copy(buf[ch], m.knife[ch])
		}
		return nil
	}
}
