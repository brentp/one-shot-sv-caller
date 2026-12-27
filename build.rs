use std::env;
use std::path::PathBuf;
use std::process::Command;

fn main() {
    println!("cargo:rerun-if-changed=src/hts_shim.c");
    let out_dir = PathBuf::from(env::var("OUT_DIR").unwrap());
    let obj = out_dir.join("hts_shim.o");
    let lib = out_dir.join("libhts_shim.a");

    let status = Command::new("gcc")
        .args([
            "-O3",
            "-fPIC",
            "-I/usr/local/include",
            "-c",
            "src/hts_shim.c",
            "-o",
            obj.to_str().unwrap(),
        ])
        .status()
        .expect("failed to run gcc");
    assert!(status.success(), "gcc failed compiling hts_shim.c");

    let status = Command::new("ar")
        .args(["rcs", lib.to_str().unwrap(), obj.to_str().unwrap()])
        .status()
        .expect("failed to run ar");
    assert!(status.success(), "ar failed");

    println!("cargo:rustc-link-search=native={}", out_dir.display());
    println!("cargo:rustc-link-search=native=/usr/local/lib");
    println!("cargo:rustc-link-lib=static=hts_shim");
    println!("cargo:rustc-link-lib=dylib=hts");
    println!("cargo:rustc-link-arg=-Wl,-rpath,/usr/local/lib");
}
