package main

import (
	"errors"
	"io"
	"syscall/js"
	"unsafe"

	"github.com/neputevshina/nanowarp"
	"github.com/neputevshina/nanowarp/dspio"
)

const four = int(unsafe.Sizeof(float32(0)))

// jsf32array is a float32 buffer shared with JavaScript.
type jsf32array struct {
	ArrayBuffer  js.Value
	Float32Array js.Value
	Uint8Array   js.Value
}

func (j *jsf32array) upload(buf []float32) int {
	ub := unsafe.Slice((*byte)(unsafe.Pointer(&buf[0])), len(buf)*four)
	n := js.CopyBytesToJS(j.Uint8Array, ub)
	if n%four != 0 {
		panic(`fatal: resized buffer`)
	}
	return n / four
}

func (j *jsf32array) download(buf []float32) int {
	ub := unsafe.Slice((*byte)(unsafe.Pointer(&buf[0])), len(buf)*four)
	n := js.CopyBytesToGo(ub, j.Uint8Array)
	if n%four != 0 {
		panic(`fatal: resized buffer`)
	}
	return n / four
}

func makejsfloat32array(n int) (j *jsf32array) {
	j = &jsf32array{}
	j.ArrayBuffer = js.Global().New("ArrayBuffer", n*four)
	j.Uint8Array = js.Global().New("Uint8Array", j.ArrayBuffer, 0, n*four)
	j.Float32Array = js.Global().New("Float32Array", j.ArrayBuffer, 0, n)
	return j
}

type jsFFT struct {
	len  int
	a, b *jsf32array
	conv []float32
	fft  js.Value
}

func NewJsMakeFFT(jsmakefft js.Value) func(nfft int) nanowarp.Fourier {
	return func(nfft int) nanowarp.Fourier {
		j := &jsFFT{}
		j.fft = jsmakefft.Invoke(nfft)
		j.a = makejsfloat32array(nfft)
		j.b = makejsfloat32array(nfft)
		j.conv = make([]float32, nfft)
		return j
	}
}

func (j *jsFFT) Coefficients(dst []complex128, seq []float64) []complex128 {
	nfft := j.Len()
	if len(seq) != nfft {
		panic(`jsFFT: length of seq must be equal to nfft`)
	}
	if dst == nil {
		dst = make([]complex128, nfft/2+1)
	}
	if len(dst) != nfft/2+1 {
		panic(`jsFFT: dst is not nil and it's length is not nfft/2+1`)
	}

	for i := range seq {
		j.conv[i] = float32(seq[i])
	}
	j.a.upload(j.conv)

	j.fft.Call("enfft", j.a.Float32Array, j.b.Float32Array)

	j.b.download(j.conv)
	for i := 0; i < nfft; i += 2 {
		dst[i/2] = complex(float64(j.conv[i]), float64(j.conv[i+1]))
	}
	// Unpack bin 0 to DC and Nyquist.
	dst[nfft/2] = complex(imag(dst[0]), 0)
	dst[0] = complex(real(dst[0]), 0)
	return dst
}

func (j *jsFFT) Sequence(dst []float64, coeff []complex128) []float64 {
	nfft := j.Len()
	if len(coeff) != nfft/2+1 {
		panic(`jsFFT: length of coeff must be equal to nfft/2+1`)
	}
	if dst == nil {
		dst = make([]float64, nfft)
	}
	if len(dst) != nfft {
		panic(`jsFFT: dst is not nil and it's length is not nfft`)
	}

	// Pack DC and Nyquist to bin 0.
	coeff[0] = complex(real(coeff[0]), real(coeff[nfft/2]))
	for i := 0; i < nfft; i += 2 {
		j.conv[i+0] = float32(real(coeff[i/2]))
		j.conv[i+1] = float32(imag(coeff[i/2]))
	}
	j.b.upload(j.conv)

	j.fft.Call("defft", j.b, j.a)

	j.a.download(j.conv)
	for i := range nfft {
		dst[i] = float64(j.conv[i])
	}
	return dst
}

func (j *jsFFT) Len() int {
	if j.len == 0 {
		j.len = j.fft.Call("length").Int()
	}
	return j.len
}

var _ nanowarp.Fourier = &jsFFT{}

type jsGrainSeeker struct {
	nch int

	bufs      []*jsf32array
	floatcast js.Value

	floatbuf []float32
	gs       js.Value
}

func NewJsGrainSeeker(jsgrainseeker js.Value) dspio.GrainSeeker {
	j := &jsGrainSeeker{
		gs: jsgrainseeker,
	}
	j.nch = j.gs.Call("nchRead").Int()
	j.bufs = make([]*jsf32array, j.nch)
	j.floatcast = js.Global().New("Array", j.nch)
	for ch := range j.nch {
		j.bufs[ch] = makejsfloat32array(32000)
		j.floatcast.SetIndex(ch, j.bufs[ch].Float32Array)
	}
	j.floatbuf = make([]float32, 32000)
	return j
}

func (j *jsGrainSeeker) GrainSeek(prr error, offset int64, out [][]float64) error {
	if prr != nil {
		return prr
	}

	e := j.gs.Call("grainSeek", offset, len(out[0]), j.floatcast).String()
	if e != "" {
		return errors.New(e)
	}

	for ch := range j.NchRead() {
		_ = j.bufs[ch].download(j.floatbuf)
		for w := range len(out[0]) {
			out[ch][w] = float64(j.floatbuf[w])
		}
	}
	return nil
}

func (j *jsGrainSeeker) NchRead() int { return j.nch }

var _ dspio.GrainSeeker = &jsGrainSeeker{}

type jsSignalWriter struct {
	blocksize int
	nch       int

	bufs      []*jsf32array
	floatcast js.Value

	floatbuf []float32
	gs       js.Value
}

func NewJsSignalWriter(jssignalwriter js.Value) dspio.SignalWriter {
	j := &jsSignalWriter{
		gs: jssignalwriter,
	}
	j.nch = j.gs.Call("nchWrite").Int()
	j.bufs = make([]*jsf32array, j.nch)
	j.blocksize = j.gs.Get("blocksize").Int()
	j.floatcast = js.Global().New("Array", j.nch)
	for ch := range j.nch {
		j.bufs[ch] = makejsfloat32array(j.blocksize)
		j.floatcast.SetIndex(ch, j.bufs[ch].Float32Array)
	}
	j.floatbuf = make([]float32, j.blocksize)
	return j
}

func (j *jsSignalWriter) SignalWrite(prr error, buf [][]float64) (n int, err error) {
	if prr != nil {
		return 0, prr
	}
	for ch := range j.NchWrite() {
		for w := range buf[ch] {
			j.floatbuf[w] = float32(buf[ch][w])
		}
		j.bufs[ch].upload(j.floatbuf)
	}

	o := j.gs.Call("signalWrite", j.floatcast)
	jn, jerr := o.Index(0).Int(), o.Index(1).String()
	if jerr == "eof" {
		return jn, io.EOF
	}

	return jn, errors.New(jerr)
}

func (j *jsSignalWriter) NchWrite() int { return j.nch }

var _ dspio.SignalWriter = &jsSignalWriter{}

// func NanowarpJs(samplerate, nch int, jsgrainseeker, jssignalwriter, jsmakefft js.Value) {
// 	gs := NewJsGrainSeeker(jsgrainseeker)
// 	sw := NewJsSignalWriter(jssignalwriter)

// 	opts := nanowarp.DefaultOptions()
// 	opts.MakeFFT = NewJsMakeFFT(jsmakefft)
// 	nw := nanowarp.New(samplerate, nch, opts)

// 	nw.Process(gs, sw, )
// }
