#[cfg(rustc_direct)]
#[path = "lib.rs"]
mod ecbench_tools_rs;

fn main() {
    std::process::exit(ecbench_tools_rs::run_cli(std::env::args()));
}
