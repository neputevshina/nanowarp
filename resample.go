package nanowarp

import (
	"context"
	"io"
	"math"

	"github.com/neputevshina/nanowarp/dspio"
)

// resampleProcess is a 30-point fractional delay sinc filter bank streaming resampler
// and has <-120dB of aliasing under 10 kHz and mirrors the region above that threshold.
//
// Occasional ≈-70dB artifacts due to phasor rounding errors are present.
func resampleProcess(ctx context.Context, rd dspio.SignalReader, wr dspio.SignalWriter, phasor *Phasor) error {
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
		select {
		case <-ctx.Done():
			err = ctx.Err()
			if err == context.Canceled {
				err = nil
			}
			return err
		default:
		}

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
	kaiser(win[:], 3)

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

// bsplinemix is a 6-point B-spline interpolation.
// It is used for formant shifting as a cheaper resampler than sincmix.
//
// Based on implementation by Olli Niemitalo.
// See “Polynomial Interpolators for High-Quality Resampling of Oversampled Audio”,
// commonly named as “deip.pdf”, pages 39-40.
func bsplinemix(sa [6]float64, x float64) float64 {
	y := func(i int) float64 { return sa[2+i] }

	ym2py2, ym1py1 := y(-2)+y(2), y(-1)+y(1)
	y2mym2, y1mym1 := y(2)-y(-2), y(1)-y(-1)
	sixthym1py1 := 1 / 6.0 * ym1py1
	c0 := 1./120*ym2py2 + 13./60*ym1py1 + 11./20*y(0)
	c1 := 1./24*y2mym2 + 5./12*y1mym1
	c2 := 1./12*ym2py2 + sixthym1py1 - 1./2*y(0)
	c3 := 1./12*y2mym2 - 1./6*y1mym1
	c4 := 1./24*ym2py2 - sixthym1py1 + 1./4*y(0)
	c5 := 1./120*(y(3)-y(-2)) + 1./24*(y(-1)-y(2)) + 1./12*(y(1)-y(0))
	return ((((c5*x+c4)*x+c3)*x+c2)*x+c1)*x + c0
}
