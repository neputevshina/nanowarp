//go:build cgo

package nanowarp

import "github.com/neputevshina/pffft"

func makefft(nfft int) Fourier {
	return pffft.NewFFT(pffft.NearestNfft(nfft))
}
