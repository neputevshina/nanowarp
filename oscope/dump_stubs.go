//go:build !oscope

package oscope

const Enabled = false

// Oscope accumulates frames of data to dump them later to a picture.
//
// It does nothing by default and can be enabled using “oscope” build tag.
func Oscope[T any](a []T, etc ...Etc) {}

func Dump(err error, topath string) error { return nil }

func Histo(v float64, etc ...Etc) {}
