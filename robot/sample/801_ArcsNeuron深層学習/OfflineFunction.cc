//! @file OfflineFunction.cc
//! @brief ARCS6 オフライン計算用メインコード
//! @date 2026/12/31
//! @author Yokokura, Yuki
//!
//! @par オフライン計算用のメインコード
//! - 「make offline」でコンパイルすると，いつものARCS制御用のコードは走らずに，
//!    このソースコードのみが走るようになる。
//! - ARCSライブラリはもちろんそのままいつも通り使用可能。
//! - 従って，オフラインで何か計算をしたいときに，このソースコードに記述すれば良い。
//!
// Copyright (C) 2011-2025 Yokokura, Yuki
// MIT License. For details, see the LICENSE file.

// 基本のインクルードファイル
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <cmath>
#include <complex>
#include <array>

// 追加のARCSライブラリをここに記述
#include "ArcsMatrix.hh"
#include "ArcsNeuron.hh"
#include "CsvManipulator.hh"

using namespace ARCS;
using namespace ArcsNeuron;

//! @brief double 型のスカラー式について順伝播の値と逆伝播の勾配を検証する。
//! @details 基本16式と分岐・再代入などの追加試験を、同じ勾配テープを初期化しながら計算する。
//! 各変数の勾配の期待値は、出力の偏微分に出力勾配を掛けて求める。
//! @retval true 全試験の値、勾配、初期化の検証に合格した場合
//! @retval false 一つでも期待値と一致しない場合
bool AutoDiffTestCode(){
	bool passed = true;
	// 固定長の演算履歴とVSMを一度だけ確保し、全試験で再利用する。
	ArcsNeuStack<double> gt;

	//! @brief 1式の順伝播、逆伝播、テープ初期化を検証し、失敗時に passed を false にする。
	//! @param[in] expression 結果に併記する試験名または式
	//! @param[in] evaluate x, W, V, b を受け取り、出力変数を返す関数
	//! @param[in] expectedY 順伝播の期待値
	//! @param[in] dx 入力 x の勾配の期待値
	//! @param[in] dW 重み W の勾配の期待値
	//! @param[in] dV 重み V の勾配の期待値
	//! @param[in] db バイアス b の勾配の期待値
	//! @param[in] input 入力 x の値（既定値3）
	//! @param[in] seed 出力に与える初期勾配（既定値7）
	auto check = [&](const char* expression, auto evaluate, double expectedY,
	                 double dx, double dW, double dV, double db, double input = 3, double seed = 7){
		// 全エッジ変数で同じテープを共有し、逆伝播が終わるまで保持する。
		ArcsNeu<double> x(&gt), W(&gt), V(&gt), b(&gt), y(&gt);
		x = input;
		W = 10;
		V = 5;
		b = 1.1;

		// 順伝播。各演算をテープに記録し、y から最後の演算が確保したVSMの実体を参照する。
		y = evaluate(x, W, V, b);

		// 逆伝播。テープに記録した変数の勾配をクリアしてから y に初期勾配を与える。
		// 演算を逆順にたどり、分岐した経路からの寄与を各入力に加算する。
		gt.ClearGradient();
		y.SetGradient(seed);
		gt.CalcBackward();

		// 浮動小数点の丸め誤差を許容し、未使用変数の勾配が0であることも確認する。
		//! @brief 絶対誤差による一致判定
		//! @param[in] a 実測値
		//! @param[in] b 期待値
		//! @return 絶対誤差が 1e-10 未満なら true
		auto equal = [](double a, double b){ return std::abs(a - b) < 1e-10; };
		const bool ok = equal(y.GetValue(), expectedY) && equal(x.GetGradient(), dx)
		             && equal(W.GetGradient(), dW) && equal(V.GetGradient(), dV)
		             && equal(b.GetGradient(), db) && equal(y.GetGradient(), seed);
		printf("%s %-23s x=%g seed=%g y=%g grad(x,W,V,b)=(%g,%g,%g,%g)\n",
		       ok ? "PASS" : "FAIL", expression, input, seed, y.GetValue(),
		       x.GetGradient(), W.GetGradient(), V.GetGradient(), b.GetGradient());
		// 不一致の場合は演算履歴と中間値を表示し、残りの試験も続行する。
		if(!ok){
			printf("Expected y=%g grad=(%g,%g,%g,%g)\n", expectedY, dx, dW, dV, db);
			gt.DispStack();
			gt.DispVarStack();
			passed = false;
		}
		// エッジ変数の生存中に勾配をクリアし、値が保持されることを確認する。
		gt.ClearGradient();
		if(x.GetGradient() != 0 || W.GetGradient() != 0 || V.GetGradient() != 0 ||
		   b.GetGradient() != 0 || y.GetGradient() != 0 || !equal(y.GetValue(), expectedY)){
			printf("FAIL ClearGradient: %s\n", expression);
			passed = false;
		}
		// 履歴を破棄した後の逆伝播では、入力に勾配が伝わらないことを確認する。
		gt.ClearStack();
		// VSMも空になるため、同じ変数に新しい入力を登録する。
		x = input; W = 10; V = 5; b = 1.1; y = expectedY;
		y.SetGradient(seed);
		gt.CalcBackward();
		if(x.GetGradient() != 0 || W.GetGradient() != 0 || V.GetGradient() != 0 || b.GetGradient() != 0){
			printf("FAIL ClearStack: %s\n", expression);
			passed = false;
		}
		gt.ClearStack();
	};

	// 期待値は順伝播の出力、続いて出力勾配を掛けた x, W, V, b の勾配

	// 左辺値同士の加算。x と b の両方に出力勾配 7 が伝わる。
	check("x + b", [](auto& x, auto& W, auto& V, auto& b){ return x + b; }, 4.1, 7, 0, 0, 7);

	// 左辺値同士の乗算。x の勾配は 7W = 70、W の勾配は 7x = 21。
	check("W*x", [](auto& x, auto& W, auto& V, auto& b){ return W*x; }, 30, 70, 21, 0, 0);

	// 左辺値＋右辺値。右辺の積 W*x が逆伝播まで保持されることを確認する。
	check("b + W*x", [](auto& x, auto& W, auto& V, auto& b){ return b + W*x; }, 31.1, 70, 21, 0, 7);

	// 右辺値＋左辺値。加算の左右を入れ替えても直前の式と値・勾配が一致する。
	check("W*x + b", [](auto& x, auto& W, auto& V, auto& b){ return W*x + b; }, 31.1, 70, 21, 0, 7);

	// 右辺値同士の加算。二つの積を保持し、V に 7b、b に 7V が伝わることを確認する。
	check("W*x + V*b", [](auto& x, auto& W, auto& V, auto& b){ return W*x + V*b; }, 35.5, 70, 21, 7.7, 35);

	// 両方の積で W を共有する。W の勾配は 7x + 7b = 28.7。
	check("W*x + W*b", [](auto& x, auto& W, auto& V, auto& b){ return W*x + W*b; }, 41, 70, 28.7, 0, 70);

	// 左辺値×右辺値。W でくくっても展開形と同じ勾配になる。
	check("W*(x + b)", [](auto& x, auto& W, auto& V, auto& b){ return W*(x + b); }, 41, 70, 28.7, 0, 70);

	// 右辺値×左辺値。和を構成する W と V にそれぞれ 7x が伝わる。
	check("(W + V)*x", [](auto& x, auto& W, auto& V, auto& b){ return (W + V)*x; }, 45, 105, 21, 21, 0);

	// 右辺値同士の乗算。x と b の勾配は 7(W + V)、W と V の勾配は 7(x + b)。
	check("(W + V)*(x + b)", [](auto& x, auto& W, auto& V, auto& b){ return (W + V)*(x + b); }, 61.5, 105, 28.7, 28.7, 105);

	// 直前の式を展開し、各変数への二つの経路を加算すると同じ結果になることを確認する。
	check("W*x + W*b + V*x + V*b", [](auto& x, auto& W, auto& V, auto& b){ return W*x + W*b + V*x + V*b; }, 61.5, 105, 28.7, 28.7, 105);

	// 加算で x を2回使うため、x の勾配は 7 + 7 = 14。
	check("x + b + x", [](auto& x, auto& W, auto& V, auto& b){ return x + b + x; }, 7.1, 14, 0, 0, 7);

	// 乗算を経由する経路と直接の経路があり、x の勾配は 7W + 7 = 77。
	check("W*x + x", [](auto& x, auto& W, auto& V, auto& b){ return W*x + x; }, 33, 77, 21, 0, 0);

	// 左辺値を ReLU に渡す。x > 0 なので出力勾配がそのまま伝わる。
	check("ReLU(x)", [](auto& x, auto& W, auto& V, auto& b){ return ReLU(x); }, 3, 7, 0, 0, 0);

	// 右辺値を ReLU に渡す。W*x + b > 0 なので勾配は一次式の場合と同じ。
	check("ReLU(W*x + b)", [](auto& x, auto& W, auto& V, auto& b){ return ReLU(W*x + b); }, 31.1, 70, 21, 0, 7);

	// ReLU の出力に V を掛ける。V の勾配は 7 × 31.1、ReLU に戻る勾配は 7V。
	check("V*ReLU(W*x + b)", [](auto& x, auto& W, auto& V, auto& b){ return V*ReLU(W*x + b); }, 155.5, 350, 105, 217.7, 35);

	// スキップ接続。x の勾配は ReLU を経由する 70 と直接伝わる 7 の和。
	check("ReLU(W*x + b) + x", [](auto& x, auto& W, auto& V, auto& b){ return ReLU(W*x + b) + x; }, 34.1, 77, 21, 0, 7);

	// 同じ x を乗算の両入力に渡す。両方の寄与を加算すると 7 × 2x = 42。
	check("x*x", [](auto& x, auto& W, auto& V, auto& b){ return x*x; }, 9, 42, 0, 0, 0);

	// 同じ x を加算の両入力に渡す。x の勾配は 7 + 7 = 14。
	check("x + x", [](auto& x, auto& W, auto& V, auto& b){ return x + x; }, 6, 14, 0, 0, 0);

	// 正入力では ReLU を経由する経路と直接の経路からそれぞれ 7 が伝わる。
	check("ReLU(x) + x", [](auto& x, auto& W, auto& V, auto& b){ return ReLU(x) + x; }, 6, 14, 0, 0, 0);

	// 積の微分により、x の勾配は 7 × (ReLU'(x) × x + ReLU(x)) = 42。
	check("ReLU(x)*x", [](auto& x, auto& W, auto& V, auto& b){ return ReLU(x)*x; }, 9, 42, 0, 0, 0);

	// ReLUの負入力、原点、負の出力勾配と分岐の確認

	// 負入力では ReLU 側の寄与は0。直接伝わった勾配 7 が消えないことを確認する。
	check("ReLU(x) + x", [](auto& x, auto& W, auto& V, auto& b){ return ReLU(x) + x; }, -3, 7, 0, 0, 0, -3);

	// 原点での ReLU の微分値を0と定め、直接経路の勾配 7 だけを残す。
	check("ReLU(x) + x", [](auto& x, auto& W, auto& V, auto& b){ return ReLU(x) + x; }, 0, 7, 0, 0, 0, 0);

	// 正入力では負の勾配も通すため、x の勾配は (-7) + (-7) = -14。
	check("ReLU(x) + x", [](auto& x, auto& W, auto& V, auto& b){ return ReLU(x) + x; }, 6, -14, 0, 0, 0, 3, -7);

	// 演算結果の初期化方法やローカル変数の寿命によらず、W*x + b の勾配は同じ。
	check("auto z = W*x", [](auto& x, auto& W, auto&, auto& b){
		auto z = W*x;
		return z + b;
	}, 31.1, 70, 21, 0, 7);

	check("direct initialization", [](auto& x, auto& W, auto&, auto& b){
		ArcsNeu<double> z(W*x);
		return z + b;
	}, 31.1, 70, 21, 0, 7);

	// z の寿命が終了しても、代入先はVSM上の積を参照できる。
	check("copy assignment", [](auto& x, auto& W, auto&, auto&){
		ArcsNeu<double> result;
		{
			ArcsNeu<double> z = W*x;
			result = z;
		}
		return result;
	}, 30, 70, 21, 0, 0);

	// 中間変数を繰り返し更新しても、各演算の入力と出力は別の実体を指す。
	check("layer reassignment", [](auto& x, auto& W, auto& V, auto& b){
		auto z = W*x + b;
		z = ReLU(z);
		z = V*z;
		return z;
	}, 155.5, 350, 105, 217.7, 35);

	// 受け取らなかった積にも出力先があり、勾配0のまま逆伝播できる。
	check("unused product", [](auto& x, auto& W, auto&, auto& b){
		W*x;
		return x + b;
	}, 4.1, 7, 0, 0, 7);

	// 再代入前の入力はコピーして保持し、各世代の値と勾配を個別に確認する。
	ArcsNeu<double> x(&gt), W(&gt);
	x = 3;
	W = 10;
	// コピーは同じ実体を参照する。以降の x への代入では x0 の参照先は変わらない。
	auto x0 = x;
	x = W*x;
	auto x1 = x;
	x = W*x;
	gt.ClearGradient();
	x.SetGradient(1);
	gt.CalcBackward();
	// x = W² x0 より、入力勾配は W²、重みの勾配は 2W x0。
	const bool self = x.GetValue() == 300 && x.GetGradient() == 1 &&
		x1.GetValue() == 30 && x1.GetGradient() == 10 &&
		x0.GetValue() == 3 && x0.GetGradient() == 100 && W.GetGradient() == 60;
	printf("%s repeated x = W*x\n", self ? "PASS" : "FAIL");
	passed &= self;
	gt.ClearStack();

	// 数値を再代入しても、逆伝播には順伝播時の入力 3 を用いる。
	x = 3;
	W = 10;
	// 再代入前の入力に勾配が戻り、新しい入力には伝わらないことを区別して調べる。
	auto original = x;
	auto y = W*x;
	x = 100;
	gt.ClearGradient();
	y.SetGradient(1);
	gt.CalcBackward();
	const bool overwrite = y.GetValue() == 30 && W.GetGradient() == 3 &&
		original.GetGradient() == 10 && x.GetValue() == 100 && x.GetGradient() == 0;
	printf("%s scalar reassignment\n", overwrite ? "PASS" : "FAIL");
	passed &= overwrite;
	return passed;
}

//! @brief 固定した計算グラフで入力変更と勾配降下法による反復学習を検証する。
//! @retval true 全反復で順伝播値と勾配が理論値に一致し、最終パラメータも正しい場合
//! @retval false いずれかの反復で不一致が生じた場合
bool RepeatTestCode(){
	ArcsNeuStack<double> gt;
	ArcsNeu<double> x(&gt), W(&gt), b(&gt);
	x = 0;
	W = 1;
	b = 0;
	auto input = x;	// コピーを介した値の更新も計算グラフに反映されることを確認する。
	auto y = ReLU(W*x + b) + x;

	// ADSMとVSMの容量を超える回数を、グラフを作り直さずに実行する。
	for(size_t i = 0; i < 10000; ++i){
		const double v = int(i % 5) - 2;
		const double w = (i % 2 == 0) ? 2 : -1;
		const double bias = int(i % 3) - 1;
		const double seed = (i % 7 == 0) ? -3 : 2;
		input.SetValue(v);
		W.SetValue(w);
		b.SetValue(bias);
		gt.CalcForward();
		gt.ClearGradient();
		y.SetGradient(seed);
		gt.CalcBackward();

		// ReLUの入力が0以下なら直接経路だけが x に寄与する。
		// 小さい整数だけで計算するため、丸め誤差を許容せずに比較できる。
		const double z = w*v + bias;
		const double dz = z > 0 ? seed : 0;
		if(y.GetValue() != (z > 0 ? z : 0) + v || x.GetGradient() != seed + w*dz ||
		   W.GetGradient() != v*dz || b.GetGradient() != dz){
			printf("FAIL repeated ReLU step=%zu\n", i);
			return false;
		}
	}
	printf("PASS repeated ReLU (10000 steps)\n");

	// 別の計算グラフに切り替えるため、ここで一度だけ両スタックを初期化する。
	gt.ClearStack();
	x = 1;
	W = 3;
	b = 1;
	y = W*x + b;

	// 損失 L = y²/2、学習率 1/4。x = 1 なので W と b の勾配はともに y。
	// 両方から y/4 を引くと次の出力は半分になり、W - b = 2 は保存される。
	double expected = 4;
	for(size_t i = 0; i < 20; ++i){
		gt.CalcForward();
		gt.ClearGradient();
		y.SetGradient(y.GetValue());
		gt.CalcBackward();
		if(y.GetValue() != expected || W.GetGradient() != expected || b.GetGradient() != expected){
			printf("FAIL gradient descent step=%zu\n", i);
			return false;
		}
		W.SetValue(W.GetValue() - 0.25*W.GetGradient());
		b.SetValue(b.GetValue() - 0.25*b.GetGradient());
		expected *= 0.5;
	}
	// 最終更新後の出力と、和・差から求めた各パラメータを照合する。
	gt.CalcForward();
	const bool ok = y.GetValue() == expected && W.GetValue() == 1 + expected/2 &&
	                b.GetValue() == -1 + expected/2;
	printf("%s gradient descent (20 steps) y=%g\n", ok ? "PASS" : "FAIL", y.GetValue());
	return ok;
}

//! @brief オフライン計算モードで自動微分の全試験を実行する。
//! @return 全試験に合格した場合は EXIT_SUCCESS、それ以外は EXIT_FAILURE。
int main(){
	printf("ARCS OFFLINE CALCULATION MODE\n");
	const bool basic = AutoDiffTestCode();
	const bool repeated = RepeatTestCode();
	return basic && repeated ? EXIT_SUCCESS : EXIT_FAILURE;
}
