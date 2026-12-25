//! ハイフンを戻した候補を表示する: `dehyph NAME...` / stdin
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let names: Vec<String> = if args.is_empty() { std::io::stdin().lines().map_while(Result::ok).collect() } else { args };
    for n in names {
        println!("{n}");
        for c in name2struct::dehyphen::candidates(&n) {
            println!("  {c}");
        }
    }
}
