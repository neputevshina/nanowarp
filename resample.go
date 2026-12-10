package nanowarp

import (
	"io"
	"math"

	"github.com/neputevshina/nanowarp/dspio"
)

// ResampleProcess is a 30-point fractional delay sinc filter bank streaming resampler
// and has <-120dB of aliasing under 15 kHz and mirrors the region above that threshold.
//
// Occasional ≈-70dB artifacts due to phasor rounding errors are present.
func ResampleProcess(rd dspio.SignalReader, wr dspio.SignalWriter, phasor *Phasor) error {
	// SLOP: Opus 5.5 helped to fix this into working state.
	// 	 None of this code is generated.
	const maxstretch = 32
	const blocksize = 1024
	const nfilt = nsinc

	inc, outc := 0.0, 0.0

	j := 0.
	nch := rd.NchRead()

	in := make2[float64](nch, blocksize+nfilt)
	out := make2[float64](nch, (blocksize+nfilt)*maxstretch)
	knife := make([][]float64, nch)

	var err error
	prevblocksize := blocksize
	for {
		for ch := range nch {
			copy(in[ch][:nfilt-1], in[ch][prevblocksize:])
			knife[ch] = in[ch][nfilt-1:]
		}
		prevblocksize, err = rd.SignalRead(nil, knife)
		if err != nil {
			if err == io.EOF {
				err = nil
			}
			return err
		}

		outc = j
		i := inc
		for ; ; j++ {
			i = phasor.SampleJ(j)
			if i-inc >= float64(prevblocksize) {
				break
			}
			if j-outc >= float64(len(out[0])) {
				return dspio.ErrSpillover
			}
			for ch := range nch {
				var sa [nfilt]float64
				copy(sa[:], in[ch][int(i-inc):])
				// FIXME Occasionally, due to the nature of floating point values,
				// x starts to oscillate in the following pattern:
				//
				//	0 0.5 1 0.5 0 0.5 1 0.5 0
				//
				// This results in some small amount of artifacts, which are not
				// frequency-dependent, but time-dependent.
				//
				// B-spline does not produce such behavior simply because
				// it is a strictly positive function.
				_, x := math.Modf(i - inc)
				out[ch][int(j-outc)] = sincmix(sa, x, phasor.Dy(j))
			}
		}
		inc += float64(prevblocksize)

		for ch := range nch {
			knife[ch] = out[ch][:int(j-outc)]
		}
		_, err = wr.SignalWrite(nil, knife)
		if err != nil {
			return err
		}
	}
	// This function is expected to exit when io.EOF is encountered.
}

// sincmix is an [nsinc]-point sinc interpolation.
//
// TODO Vectorize.
func sincmix(sa [nsinc]float64, x, speed float64) (out float64) {
	var fir [nsinc]float64

	speed = max(1, speed)

	f, e := math.Frexp(speed)
	// This is a brave approximation of 1+log2(f).
	l := 2*f - 1

	for i := range nsinc {
		fir[i] = mix(sincs[int(x*1024)][i][e-1], sincs[int(x*1024)][i][e], l)
	}

	for i := range nsinc {
		out += sa[i] * fir[i]
	}
	return
}

const nsinc = 30

var sincs [1024][nsinc][5]float64

func init() {
	// No, windowing based on fractional indexes does not make a difference.
	var win [nsinc]float64
	kaiser(win[:], 5)

	for j := range sincs[0][0] {
		cutoff := 1 / float64(int(1)<<j) // TODO File a compiler bug, int() should not be required
		for i := range sincs {
			x := float64(i) / float64(len(sincs))
			acc := 0.
			for n := range nsinc {
				y := float64(n-(nsinc/2-1)) - x
				sincs[i][n][j] = sinc(cutoff*y) * win[n]
				acc += sincs[i][n][j]
			}
			for n := range nsinc {
				sincs[i][n][j] /= acc
			}
		}
	}
}

func sinc(x float64) float64 {
	if x == 0 {
		return 1
	}
	x *= math.Pi
	return math.Sin(x) / x
}
