package main

import (
	"syscall/js"
	"unsafe"

	"github.com/neputevshina/nanowarp"
)

type JsFFT struct {
	len    int
	a, b   []byte
	ja, jb js.Value
	new    js.Value
	fft    js.Value
}

func NewJsFFT(jsnew js.Value, nfft int) nanowarp.Fourier {
	j := &JsFFT{}

	j.new = jsnew
	j.fft = jsnew.Invoke(nfft)
	const four = int(unsafe.Sizeof(float32(0)))
	j.a = make([]byte, nfft*four)
	j.b = make([]byte, nfft*four)
	j.ja = js.Global().Get("Uint8Array").Invoke(nfft * four)
	j.jb = js.Global().Get("Uint8Array").Invoke(nfft * four)

	return j
}

func (j *JsFFT) Coefficients(dst []complex128, seq []float64) []complex128 {
	nfft := j.Len()
	cseq := unsafe.Slice((*float32)(unsafe.Pointer(&j.a[0])), nfft)
	for i := range cseq {
		cseq[i] = float32(seq[i])
	}
	js.CopyBytesToJS(j.ja, j.a)
	j.fft.Call("enfft", j.ja, j.jb)
	js.CopyBytesToGo(j.b, j.jb)
	ccoeff := unsafe.Slice((*float32)(unsafe.Pointer(&j.b[0])), nfft)
	for i := 0; i < nfft; i += 2 {
		dst[i/2] = complex(float64(ccoeff[i]), float64(ccoeff[i+1]))
	}
	// Unpack bin 0 to DC and Nyquist.
	dst[nfft/2] = complex(imag(dst[0]), 0)
	dst[0] = complex(real(dst[0]), 0)
	return dst
}

func (j *JsFFT) Sequence(dst []float64, coeff []complex128) []float64 {
	panic("unimplemented")
}

func (j *JsFFT) Len() int {
	if j.len == 0 {
		j.len = j.fft.Call("length").Int()
	}
	return j.len
}

var _ nanowarp.Fourier = &JsFFT{}
