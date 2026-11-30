//! `isotache`: run a settlement case from a TOML file.

use clap::{Parser, Subcommand, ValueEnum};
use isotache_cli::{design, output, plates, Case, CliError};
use isotache_fit::{FitParam, LmOptions, ParamKind, TimeGrid};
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
    /// For a case with Terzaghi consolidation: the kv, kh and ck per layer
    /// that give the Darcy model the same cv and ch
    DarcyFromCv {
        /// Case file (TOML) with consolidation = "terzaghi"
        case: PathBuf,
        /// The vertical to take the stresses from. Default: the first of output.xs
        #[arg(short, long, allow_negative_numbers = true)]
        x: Option<f64>,
    },
    /// For a case with loads that give a `level`: the loads that reach
    /// the levels, as `[[load]]` tables
    Levels {
        /// Case file (TOML)
        case: PathBuf,
    },
    /// The settlement in the period of the `[design]` table, against its target
    Residual {
        /// Case file (TOML) with a [design] table
        case: PathBuf,
    },
    /// Change one thing in the case until the residual settlement is the
    /// allowed one of the `[design]` table
    Design {
        /// Case file (TOML) with a [design] table
        case: PathBuf,
        /// What to change
        #[arg(long, value_enum)]
        vary: VaryKind,
        /// For `level` and `wait`: the number of the load, 1 for the first [[load]] of the file
        #[arg(long)]
        load: Option<usize>,
        /// Lowest value to try
        #[arg(long, allow_negative_numbers = true)]
        min: f64,
        /// Highest value to try
        #[arg(long, allow_negative_numbers = true)]
        max: f64,
        /// Do not solve: print the residual settlement at this many values from min to max
        #[arg(long)]
        table: Option<usize>,
    },
    /// Monte Carlo over the soils that have a `variation` table
    Mc {
        /// Case file (TOML)
        case: PathBuf,
        /// Number of realisations (overrides the case file)
        #[arg(short = 'n', long)]
        realisations: Option<usize>,
        /// Seed of the random generator (overrides the case file)
        #[arg(long)]
        seed: Option<u64>,
        /// Write montecarlo.csv into this directory
        #[arg(short, long)]
        out: Option<PathBuf>,
    },
    /// Calibrate soil parameters on settlement plate readings
    Fit {
        /// Case file (TOML)
        case: PathBuf,
        /// Plate readings (CSV): x_m, t_day, settlement_m[, weight]
        plates: PathBuf,
        /// Soil to fit; repeat for more. Default: every soil in the case
        #[arg(short, long = "soil")]
        soils: Vec<String>,
        /// What to fit per soil
        #[arg(short, long, value_enum, value_delimiter = ',', default_value = "k,pop")]
        params: Vec<FitKind>,
        /// Write fit_residuals.csv into this directory
        #[arg(short, long)]
        out: Option<PathBuf>,
    },
}

#[derive(Clone, Copy, PartialEq, ValueEnum)]
enum FitKind {
    /// multiplier on kv and kh together (with Terzaghi consolidation: cv and ch)
    K,
    /// multiplier on b (or CR)
    B,
    /// multiplier on c (or C_alpha)
    C,
    /// shift of POP in kPa
    Pop,
}

impl FitKind {
    fn kind(self) -> ParamKind {
        match self {
            FitKind::K => ParamKind::Permeability,
            FitKind::B => ParamKind::B,
            FitKind::C => ParamKind::C,
            FitKind::Pop => ParamKind::Pop,
        }
    }
}

#[derive(Clone, Copy, ValueEnum)]
enum VaryKind {
    /// drains.spacing [m]
    Spacing,
    /// drains.t_install [day]
    Install,
    /// the highest level of a load with `level` [m]; needs --load
    Level,
    /// a delay of a load and everything after it [day]; needs --load
    Wait,
}

/// Read the case and print the remarks of the model on it to stderr.
fn load(path: &std::path::Path) -> Result<Case, CliError> {
    let case = Case::load(path)?;
    if let Some(fit) = &case.levels {
        eprintln!("levels: the fill thickness was fitted to the settlement in {} runs (see `isotache levels`)", fit.runs);
    }
    for w in case.section.warnings() {
        eprintln!("warning: {w}");
    }
    Ok(case)
}

fn execute(cli: Cli) -> Result<(), CliError> {
    match cli.command {
        Command::Run { case, out, no_files } => {
            let case = load(&case)?;
            let res = case.run()?;
            print!("{}", output::settlement_table(&res));
            if !no_files {
                let mut written = output::write_all(&out, &res)?;
                if case.state {
                    written.extend(output::write_states(&out, &case.section, &res)?);
                }
                println!("{} files written to {}", written.len(), out.display());
            }
        }
        Command::Mc { case, realisations, seed, out } => {
            let mut c = load(&case)?;
            if let Some(n) = realisations {
                c.monte_carlo.realisations = n;
            }
            if let Some(s) = seed {
                c.monte_carlo.seed = s;
            }
            let res = c.run_monte_carlo()?;
            print!("{}", output::monte_carlo_report(&res, c.monte_carlo.residual));
            if let Some(dir) = out {
                let path = output::write_monte_carlo(&dir, &res)?;
                println!("\nquantiles written to {}", path.display());
            }
        }
        Command::Fit { case, plates, mut soils, params, out } => {
            let c = load(&case)?;
            let obs = plates::load(&plates)?;
            if soils.is_empty() {
                for l in &c.section.layers {
                    if !soils.contains(&l.soil.name) {
                        soils.push(l.soil.name.clone());
                    }
                }
            }
            let mut fit_params = Vec::new();
            for soil in &soils {
                for kind in &params {
                    fit_params.push(FitParam::new(&c.section, soil, kind.kind())?);
                }
            }
            let grid = TimeGrid { dt0: c.dt0, growth: c.growth, dt_max: c.dt_max };
            let res = isotache_fit::fit(&c.section, &obs, &fit_params, &grid, &LmOptions::default())?;
            print!("{}", output::fit_report(&res, obs.len()));
            if let Some(dir) = out {
                let path = output::write_fit_residuals(&dir, &obs, &res)?;
                println!("\nresiduals written to {}", path.display());
            }
        }
        Command::DarcyFromCv { case, x } => {
            let c = load(&case)?;
            let x = match x.or(c.xs.first().copied()) {
                Some(x) => x,
                None => return Err(CliError::Model(isotache1d::Error::InvalidInput("give --x or output.xs".into()))),
            };
            print!("{}", output::darcy_from_cv_report(x, &c.section.darcy_from_cv(x)?));
        }
        Command::Levels { case } => {
            let c = load(&case)?;
            match &c.levels {
                Some(fit) => print!("{}", output::levels_report(fit)),
                None => return Err(CliError::Model(isotache1d::Error::InvalidInput("no load of the case gives a `level`".into()))),
            }
        }
        Command::Residual { case } => {
            let c = load(&case)?;
            let rows = design::residual(&c)?;
            match &c.design {
                Some(d) => print!("{}", output::residual_report(d, &rows)),
                None => unreachable!("residual() refuses a case without [design]"),
            }
        }
        Command::Design { case, vary, load: number, min, max, table } => {
            let need = || number.ok_or_else(|| CliError::Model(isotache1d::Error::InvalidInput("give --load with this --vary".into())));
            let vary = match vary {
                VaryKind::Spacing => design::Vary::Spacing,
                VaryKind::Install => design::Vary::Install,
                VaryKind::Level => design::Vary::Level(need()?),
                VaryKind::Wait => design::Vary::Wait(need()?),
            };
            let text = std::fs::read_to_string(&case).map_err(|source| CliError::Io { path: case.clone(), source })?;
            let file: toml::Table = text.parse().map_err(|e: toml::de::Error| CliError::Parse(e.to_string()))?;
            match table {
                Some(n) => {
                    if n < 2 || min >= max {
                        return Err(CliError::Model(isotache1d::Error::InvalidInput("give --table 2 or more, and --min below --max".into())));
                    }
                    println!("{:>40}  largest residual settlement [m]", vary.describe());
                    for i in 0..n {
                        let v = min + (max - min) * i as f64 / (n - 1) as f64;
                        println!("{v:40.4}  {:.4}", design::trial(&file, vary, v)?);
                    }
                }
                None => {
                    let solution = design::solve(&file, vary, min, max)?;
                    print!("{}", output::design_report(vary, &solution));
                    if let Some(v) = solution.value {
                        let c = design::read(&design::apply(&file, vary, v)?)?;
                        if let Some(d) = &c.design {
                            print!("\n{}", output::residual_report(d, &design::residual(&c)?));
                        }
                    }
                }
            }
        }
        Command::Check { case } => {
            let c = load(&case)?;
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
