use super::*;
use clap::Parser;

#[derive(Parser)]
struct Args {
    #[command(flatten)]
    search: Cli,
}

fn cli(extra: &[&str]) -> Result<Cli, clap::Error> {
    Args::try_parse_from(std::iter::once("andes").chain(extra.iter().copied())).map(|a| a.search)
}

#[test]
fn the_default_model_and_seed_leave_the_engine_arguments_unchanged() {
    let c = cli(&[]).unwrap();
    assert_eq!(c.rescore_model, "percolator");
    assert!(model_args(&c).is_empty());
    assert_eq!(
        engine_args(&c, 4),
        output::percolator_args_with_threads(&[], 4)
    );
    let c = cli(&["--rescore-model", "percolator", "--rescore-seed", "42"]).unwrap();
    assert!(model_args(&c).is_empty());
}

#[test]
fn a_learner_model_and_a_seed_reach_the_engine_arguments() {
    for model in ["svm", "lda", "gbdt", "mlp"] {
        let c = cli(&["--rescore-model", model, "--rescore-seed", "7"]).unwrap();
        assert_eq!(model_args(&c), ["--rescore-model", model, "--seed", "7"]);
    }
}

#[test]
fn an_unknown_model_or_an_out_of_range_seed_is_rejected() {
    assert!(cli(&["--rescore-model", "xgboost"]).is_err());
    assert!(cli(&["--rescore-seed", "0"]).is_err());
    let max = output::PERCOLATOR_MAX_SEED;
    assert!(cli(&["--rescore-seed", &max.to_string()]).is_ok());
    assert!(cli(&["--rescore-seed", &(max + 1).to_string()]).is_err());
}
