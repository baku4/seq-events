#![doc = include_str!("../README.md")]

mod error;
mod event;
mod fasta;
mod fastq;
mod line;

pub use error::ReaderError;
pub use event::Event;
pub use fasta::FastaReader;
pub use fastq::FastqReader;
