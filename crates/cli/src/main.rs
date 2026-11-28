//! `isotache`: run a settlement case from a TOML file.

use clap::{Parser, Subcommand};
use isotache_cli::{output, Case, CliError};
use std::path::PathBuf;
use std::process::ExitCode;

#[derive(Parser)]
#[command(name = "isotache", version, about = "Quasi-2D abc-isotache settlement model")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Solve a case, print the settlement table and write the CSV files
    Run {
        /// Case file (TOML), see examples/embankment.toml
        case: PathBuf,
        /// Directory for the CSV files
        #[arg(short, long, default_value = "out")]
        out: PathBuf,
        /// Print the table only, write no files
        #[arg(long)]
        no_files: bool,
    },
    /// Read and validate a case file without solving it
    Check {
        /// Case file (TOML)
        case: PathBuf,
    },
}

fn execute(cli: Cli) -> Result<(), CliError> {
    match cli.command {
        Command::Run { case, out, no_files } => {
            let res = Case::load(&case)?.run()?;
            print!("{}", output::settlement_table(&res));
            if !no_files {
                let written = output::write_all(&out, &res)?;
                println!("{} files written to {}", written.len(), out.display());
            }
        }
        Command::Check { case } => {
            let c = Case::load(&case)?;
            println!(
                "{}: ok ({} layers, {} loads, {} verticals, {} output times)",
                case.display(),
                c.section.layers.len(),
                c.section.loads.len(),
                c.xs.len(),
                c.times.len()
            );
        }
    }
    Ok(())
}

fn main() -> ExitCode {
    match execute(Cli::parse()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}
