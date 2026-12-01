#![warn(missing_docs)]
//! cdet is mainly a command-line tool (`cdet call`, `cdet arrays`,
//! `cdet eval`); see the README for its use. Satellite detection lives in the
//! `mmsat` crate and CRAM reading in `mmst`.
//!
//! The library target exposes one piece for reuse: [`place`], a fast
//! read placer for Hi-C contact maps. It looks up unique minimizers, with no
//! alignment, at about 2 µs per read.

pub mod place;
