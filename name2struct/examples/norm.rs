//! 正規化の結果を表示する (デバッグ用)。
fn main() {
    for a in std::env::args().skip(1) {
        println!("{}", name2struct::normalize::normalize(&a).text);
    }
}
