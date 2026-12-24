//go:build !oscope

package oscope

func Oscope[T any](a []T, etc ...Etc) {}

func Dump(err error, topath string) error { return nil }

func Histo(v float64, etc ...Etc) {}
