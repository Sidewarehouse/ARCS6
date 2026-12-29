//! @file OfflineFunction.cc
//! @brief ARCS6 オフライン計算用メインコード
//! @date 2026/12/30
//! @author Yokokura, Yuki
//!
//! @par オフライン計算用のメインコード
//! - 「make offline」でコンパイルすると，いつものARCS制御用のコードは走らずに，
//!    このソースコードのみが走るようになる。
//! - ARCSライブラリはもちろんそのままいつも通り使用可能。
//! - 従って，オフラインで何か計算をしたいときに，このソースコードに記述すれば良い。
//!
// Copyright (C) 2011-2026 Yokokura, Yuki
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
#include "ArcsControl.hh"

using namespace ARCS;
using namespace ArcsMatrix;

//! @brief エントリポイント
//! @return 終了ステータス
int main(void){
	printf("ARCS OFFLINE CALCULATION MODE\n");
	
	// ここにオフライン計算のコードを記述
	// プラント状態空間モデル(適当)
	printf("◆ プラント状態空間モデル(適当)\n");
	constexpr ArcsMat<3,3> Ap = {
		-1, -2, -9,
    	 0, -1, -7,
    	-2,  6, -1
	};
	constexpr ArcsMat<3,1> bp = {
		1,
		0,
		0};
	constexpr ArcsMat<1,3> cp = {1, 0, 0};
	dispf(Ap, "% .15e");
	dispf(bp, "% .15e");
	dispf(cp, "% .15e");

	printf("◆ 連続リアプノフ方程式の解(MATLABでいうlyap)\n");
	constexpr auto Qp = ArcsMat<3,3>::eye();
	ArcsMat<3,3> Xp;
	ArcsControl::Lyapunov(Ap, Qp, Xp);		// AX + XA' + Q = 0 の解X (引数渡し版)
	Xp = ArcsControl::Lyapunov(Ap, Qp);		// AX + XA' + Q = 0 の解X (戻り値返し版)
	dispf(Xp, "% .15e");
	constexpr auto Xpx = ArcsControl::Lyapunov(Ap, Qp);		// コンパイル時に連続リアプノフ方程式を計算
	dispf(Xpx, "% .15e");
	printf("|| AX + XA' + Q || = % .15e\n\n", norm(Ap*Xp + Xp*~Ap + Qp));	// ←ほぼゼロならオーケー

	printf("◆ 離散リアプノフ方程式の解(MATLABでいうdlyap)\n");
	ArcsControl::DiscLyapunov(Ap, Qp, Xp);	// AXA' - X + Q = 0 の解X (引数渡し版)
	Xp = ArcsControl::DiscLyapunov(Ap, Qp);	// AXA' - X + Q = 0 の解X (戻り値返し版)
	dispf(Xp, "% .15e");
	constexpr auto Xpx2 = ArcsControl::DiscLyapunov(Ap, Qp);// コンパイル時に離散リアプノフ方程式を解く
	dispf(Xpx2, "% .15e");
	printf("|| AXA' - X + Q || = % .15e\n\n", norm(Ap*Xp*~Ap - Xp + Qp));	// ←ほぼゼロならオーケー

	printf("◆ 原点零点がある場合のリアプノフ方程式の解\n");
	ArcsMat<2,2> Az = {
		-3.4182, 0.0,
		 1.0,    0.0
	};
	ArcsMat<2,2> Bz = {
		4.4545e3, -9.0909e3,
		0.0,       0.0
	};
	dispf(ArcsControl::Lyapunov(Az, Bz*~Bz), "% .15e");	// リアプノフ方程式の一意な解が無い。NaNが出現。

	printf("◆ 可制御/可観測グラミアン(MATLABでいうgram)\n");
	ArcsMat<3,3> Wpc, Wpo;
	ArcsControl::GramianCtrb(Ap, bp, Wpc);	// 可制御グラミアン (引数渡し版)
	Wpc = ArcsControl::GramianCtrb(Ap, bp);	// 可制御グラミアン (戻り値返し版)
	dispf(Wpc, "% .15e");
	constexpr auto Wpcx = ArcsControl::GramianCtrb(Ap, bp);	// コンパイル時に可制御グラミアンを計算
	dispf(Wpcx, "% .15e");
	ArcsControl::GramianObsv(Ap, cp, Wpo);	// 可観測グラミアン (引数渡し版)
	Wpo = ArcsControl::GramianObsv(Ap, cp);	// 可観測グラミアン (戻り値返し版)
	dispf(Wpo, "% .15e");
	constexpr auto Wpox = ArcsControl::GramianObsv(Ap, cp);// コンパイル時に可観測グラミアンを計算
	dispf(Wpox, "% .15e");

	printf("◆ 可制御性行列/可観測性行列(MATLABでいうctrb/obsv)\n");
	ArcsMat<3,3> Uc;
	ArcsControl::CtrbMat(Ap, bp, Uc);		// 可制御性行列 (引数渡し版)
	Uc = ArcsControl::CtrbMat(Ap, bp);		// 可制御性行列 (戻り値返し版)
	dispf(Uc, "% .15e");
	ArcsMat<3,3> Uo;
	ArcsControl::ObsvMat(Ap, cp, Uo);		// 可観測性行列 (引数渡し版)
	Uo = ArcsControl::ObsvMat(Ap, cp);		// 可観測性行列 (戻り値返し版)
	dispf(Uo, "% .15e");

	printf("◆ 平衡実現(入出力平衡化、MATLABでいうbalreal)\n");
	ArcsMat<3,3> Aph, Tl, Tr;
	ArcsMat<3,1> bph;
	ArcsMat<1,3> cph;
	ArcsControl::BalanceReal(Ap, bp, cp, Aph, bph, cph);			// 平衡実現 (引数渡し版)
	ArcsControl::BalanceReal(Ap, bp, cp, Aph, bph, cph, Tl, Tr);	// 平衡実現 (引数渡し版, 平衡化変換行列も取得)
	std::tie(Aph, bph, cph) = ArcsControl::BalanceReal(Ap, bp, cp);	// 平衡実現 (タプル返し版)
	dispf(Aph, "% .15e");
	dispf(bph, "% .15e");
	dispf(cph, "% .15e");
	constexpr auto Abcph = ArcsControl::BalanceReal(Ap, bp, cp);	// コンパイル時に平衡実現
	dispf(std::get<0>(Abcph), "% .15e");
	dispf(std::get<1>(Abcph), "% .15e");
	dispf(std::get<2>(Abcph), "% .15e");
	const auto Wc  = ArcsControl::GramianCtrb(Ap, bp);
	const auto Wo  = ArcsControl::GramianObsv(Ap, cp);
	const auto Wch = ArcsControl::GramianCtrb(Aph, bph);
	const auto Woh = ArcsControl::GramianObsv(Aph, cph);
	printf("|| Wc  - Wo  || = % .15e\n",   norm(Wc - Wo));	// 平衡化前は可制御グラミアンと可観測グラミアンは違うが、
	printf("|| Wch - Woh || = % .15e\n\n", norm(Wch - Woh));// 平衡化後は可制御グラミアンと可観測グラミアンが一緒になる
	dispf(Tl*Wc*~Tl - ~Tr*Wo*Tr, "% .15e");				// 平衡化変換行列のチェック (零行列になればOK)
	dispf(Tl*Tr, "% .15e");								// 平衡化変換行列のチェック (単位行列になればOK)

	printf("◆ 離散化(MATLABでいうc2d)\n");
	// 2慣性共振系のパラメータ例
	constexpr double Ts = 100e-6;	// [s]      サンプリング時間
	constexpr double Jl = 1;		// [kgm^2]  負荷側慣性
	constexpr double Dl = 0.3;		// [Nms/rad]負荷側粘性
	constexpr double Ds = 1;		// [Nms/rad]ねじれ粘性
	constexpr double Ks = 500;		// [Nm/rad] 2慣性間のばね定数
	constexpr double Jm = 1e-4;		// [kgm^2]  モータ慣性
	constexpr double Dm = 0.1;		// [Nms/rad]モータ粘性
	constexpr double Rg = 100;		//          減速比
	constexpr double Kt = 0.04;		// [Nm/A]   トルク定数
	// 状態ベクトルの定義 xp = [ωl, θs, ωm]^T, 入力ベクトルの定義 u = [iq, tdisl]^T
	constexpr ArcsMat<3,3> Atc = {
		-(Dl + Ds)/Jl,	Ks/Jl,			Ds/(Jl*Rg)			  ,
		-1,				0,				1.0/Rg				  ,
		Ds/(Jm*Rg),		-Ks/(Jm*Rg),	-(Ds/(Rg*Rg) + Dm)/Jm
	};
	constexpr ArcsMat<3,2> Btc = {
		0		, -1.0/Jl,
		0		, 0	     ,
		Kt/Jm	, 0
	};
	constexpr ArcsMat<3,1> Btc2 = {0, 0, Kt/Jm};
	constexpr auto Ct = ArcsMat<3,3>::eye();
	constexpr ArcsMat<1,3> Ct2 = {0, 0, 1};
	ArcsMat<3,3> Atd;
	ArcsMat<3,2> Btd;
	ArcsControl::Discretize(Atc, Btc, Atd, Btd, Ts);			// 離散化 (引数渡し版)
	std::tie(Atd, Btd) = ArcsControl::Discretize(Atc, Btc, Ts);	// 離散化 (タプル返し版)
	dispf(Atd, "% .15e");
	dispf(Btd, "% .15e");
	constexpr auto ABtd = ArcsControl::Discretize<13,30>(Atc, Btc, Ts);	// コンパイル時に離散化
	dispf(std::get<0>(ABtd), "% .15e");	// ↑ パデ近似の次数を13, 積分分割数を30に設定
	dispf(std::get<1>(ABtd), "% .15e");	// 積分分割数を増やしすぎると、‘constexpr’ evaluation operation count exceeds limit of 33554432 エラーが出る

	printf("◆ システムの判定\n");
	const bool StblAtc = ArcsControl::IsStable(Atc);			// 安定性判別 (MATLABでいうisstable)
	printf("IsStable(Atc) = %s\n", (StblAtc ? "true" : "false"));
	const bool StblAp = ArcsControl::IsStable(Ap);				// 安定性判別
	printf("IsStable(Ap)  = %s\n", (StblAp ? "true" : "false"));
	const bool StblAz = ArcsControl::IsStable(Az);				// 安定性判別
	printf("IsStable(Az)  = %s\n", (StblAz ? "true" : "false"));
	ArcsMat<2,2> Ao = {
		1,  1,
		4, -2
	};
	ArcsMat<2,2> Bo = {
		1, -1,
		1, -1
	};
	ArcsMat<2,2> Co = {
		-1,  1,
		 1, -1
	};
	const bool ObsvAo   = ArcsControl::IsObsv(Ao, Co);
	printf("IsObsv(Ao, Co)   = %s\n", (ObsvAo ? "true" : "false"));		// 可観測性判定 (MATLABでいう length(A) == rank(obsv(A,C))
	const bool ObsvAtc  = ArcsControl::IsObsv(Atc, Ct);
	printf("IsObsv(Atc, Ct)  = %s\n", (ObsvAtc ? "true" : "false"));	// 可観測性判定
	const bool ObsvAtc2 = ArcsControl::IsObsv(Atc, Ct2);
	printf("IsObsv(Atc, Ct2) = %s\n", (ObsvAtc2 ? "true" : "false"));	// 可観測性判定
	const bool CtrbAo   = ArcsControl::IsCtrb(Ao, Bo);
	printf("IsCtrb(Ao, Bo)    = %s\n", (CtrbAo ? "true" : "false"));	// 可制御性判定 (MATLABでいう length(A) == rank(ctrb(A,B))
	const bool CtrbAtc  = ArcsControl::IsCtrb(Atc, Btc);
	printf("IsCtrb(Atc, Btc)  = %s\n", (CtrbAtc ? "true" : "false"));	// 可制御性判定
	const bool CtrbAtc2 = ArcsControl::IsCtrb(Atc, Btc2);
	printf("IsCtrb(Atc, Btc2) = %s\n", (CtrbAtc2 ? "true" : "false"));	// 可制御性判定
	printf("\n");

	printf("◆ 正準形式への変換\n");
	// 状態空間モデル(適当)
	constexpr ArcsMat<3,3> Acn1 = {
		-1,  2,  3,
		 0, -1,  7,
		-2,  2, -5
	};
	constexpr ArcsMat<3,1> bcn1 = { 1, 0, 0 };
	constexpr ArcsMat<1,3> ccn1 = { 1, 0, 0 };
	dispf(Acn1, "% .15e");
	dispf(bcn1, "% .15e");
	dispf(ccn1, "% .15e");
	ArcsMat<3,3> Acn1t, Pcn1;
	ArcsMat<3,1> bcn1t;
	ArcsMat<1,3> ccn1t;
	// 可観測正準形式への変換 (引数渡し版)
	ArcsControl::Canonical<ArcsControl::CanonicalForm::ACL_OBSV>(Acn1, bcn1, ccn1, Acn1t, bcn1t, ccn1t, Pcn1);
	// 可観測正準形式への変換 (タプル返し版)
	std::tie(Acn1t, bcn1t, ccn1t, Pcn1) =
	 ArcsControl::Canonical<ArcsControl::CanonicalForm::ACL_OBSV>(Acn1, bcn1, ccn1);
	dispf(Acn1t, "% .15e");
	dispf(bcn1t, "% .15e");
	dispf(ccn1t, "% .15e");
	dispf(Pcn1,  "% .15e");

	printf("\n◆ 離散系状態空間モデル\n");
	ArcsMat<2,2> Ad1 = {			// 離散系A行列
		-0.2516, -0.1684, 
		 2.784,   0.3549
	};
	ArcsMat<2,1> bd1 = {			// 離散系B行列
		0,
		3
	};
	ArcsMat<1,2> cd1 = { 0, 1 };	// 離散系C行列
	dispf(Ad1, "% .15e");
	dispf(bd1, "% .15e");
	dispf(cd1, "% .15e");
	ArcsControl::DiscStateSpace<2,1,1> Sys1(Ad1, bd1, cd1);	// 離散系状態空間モデル (宣言と同時にABC行列を設定する場合)
	ArcsControl::DiscStateSpace<2,1,1> Sys1a;	// 離散系状態空間モデル (宣言のみで…
	Sys1a.SetSystem(Ad1, bd1, cd1);				// 後からABC行列を設定する場合)
	//
	// ↓ 試しに簡易的なシミュレーションで応答計算 ↓
	constexpr size_t Kfin = 20;	// [-] 最終の離散系の時刻
	ArcsMat<1,Kfin> k1;			// 離散系時刻ベクトル
	ArcsMat<1,Kfin> y1, y1n;	// 出力応答ベクトル
	for(size_t i = 1; i <= Kfin; ++i){
		k1(1,i) = i;						// [-] 離散系の時刻
		Sys1a.SetInput1(1);					// 入力に単位ステップを与える
		Sys1a.Update();						// 状態ベクトルを更新
		y1(1,i)  = Sys1a.GetOutput1();		// 出力を取り出す (教科書通りの出力)
		y1n(1,i) = Sys1a.GetNextOutput1();	// 出力を取り出す (次サンプルの出力を先取りして取得)
	}
	MatExport MatFile1("ArcsControlTest.mat");	// 計算結果をMATファイルとして保存
	MatFile1.Save("k1", k1);	// 時刻ベクトルをMATファイルとして保存
	MatFile1.Save("y1", y1);	// 出力応答ベクトルをMATファイルとして保存
	MatFile1.Save("y1n", y1n);	// 次サンプル出力応答ベクトルをMATファイルとして保存

	printf("◆ 離散系伝達関数(パルス伝達関数)\n");
	ArcsMat<2,1> numd1 = {2, 0};		// 分子係数   2z
	ArcsMat<4,1> dend1 = {4, 0, 3, -1};	// 分母係数 /(4z^3 + 3z - 1) ← という意味
	ArcsControl::DiscTransFunc<1,3> Sys5(numd1, dend1);	// 離散系伝達関数(パルス伝達関数) (宣言と同時に係数を設定する場合)
	ArcsControl::DiscTransFunc<1,3> Sys5a;	// 離散系伝達関数 (宣言のみで…
	Sys5a.SetSystem(numd1, dend1);			// 後から係数を設定する場合)
	//
	// ↓ 試しに簡易的なシミュレーションで応答計算 ↓
	ArcsMat<1,Kfin> k5;			// 離散系時刻ベクトル
	ArcsMat<1,Kfin> y5, y5n;	// 出力応答ベクトル
	for(size_t i = 1; i <= Kfin; ++i){
		k5(1,i) = i;						// [-] 離散系の時刻
		Sys5a.SetInput(1);					// 単位ステップ入力
		Sys5a.Update();						// 状態更新
		y5(1,i) = Sys5a.GetOutput();		// 出力取得 (教科書通りの出力)
		y5n(1,i) = Sys5a.GetNextOutput();	// 出力取得 (次サンプルの出力を先取りして取得)
	}
	MatFile1.Save("k5", k5);	// 時刻ベクトルをMATファイルとして保存
	MatFile1.Save("y5", y5);	// 出力応答ベクトルをMATファイルとして保存
	MatFile1.Save("y5n", y5n);	// 次サンプル出力応答ベクトルをMATファイルとして保存
	//
	ArcsMat<3,1> numd2 = {2, 1, 0};	// 分子係数  (2z^2 + z)
	ArcsMat<3,1> dend2 = {4, 0, 3};	// 分母係数 /(4z^2 + 3) ← という意味
	ArcsControl::DiscTransFunc<2,2> Sys6(numd2, dend2);
	//
	// ↓ 試しに簡易的なシミュレーションで応答計算 ↓
	ArcsMat<1,Kfin> k6, y6;		// 離散系時刻ベクトル, 出力応答ベクトル
	for(size_t i = 1; i <= Kfin; ++i){
		k6(1,i) = i;					// [-] 離散系の時刻
		y6(1,i) = Sys6.GetResponse(1);	// ステップ応答計算 (入力→状態更新→出力取得を一括実行)
	}
	MatFile1.Save("k6", k6);	// 時刻ベクトルをMATファイルとして保存
	MatFile1.Save("y6", y6);	// 出力応答ベクトルをMATファイルとして保存

	printf("◆ 連続系状態空間モデル\n");
	constexpr double Ts2 = 10e-3;	// [s] サンプリング周期
	dispf(Atc, "% .15e");	// 連続系A行列
	dispf(Btc, "% .15e");	// 連続系B行列
	dispf(Ct, "% .15e");	// 連続系C行列
	ArcsControl::StateSpace<3,2,3> Sys2(Atc, Btc, Ct, Ts2);	// 連続系状態空間モデル (宣言と同時にABC行列を設定する場合)
	ArcsControl::StateSpace<3,2,3> Sys2a;	// 連続系状態空間モデル (宣言のみで…
	Sys2a.SetSystem(Atc, Btc, Ct, Ts2);		// 後からABC行列を設定する場合)
	//
	// ↓ 試しに簡易的なシミュレーションで応答計算 ↓
	constexpr size_t Nsim = 100;	// [-] シミュレーション点数
	ArcsMat<1,Nsim> t2;				// 連続系時刻ベクトル
	ArcsMat<3,Nsim> y2, y2n;		// 出力応答ベクトル
	for(size_t i = 1; i <= Nsim; ++i){
		t2(1,i) = Ts2*(i - 1);		// [s] 時刻
		Sys2a.SetInput2(1, 0);		// 入力1(q軸電流)に単位ステップを与える
		Sys2a.Update();				// 状態ベクトルを更新
		std::tie(y2(1,i), y2(2,i), y2(3,i))    = Sys2a.GetOutput3();	// 出力をタプルで取り出す (状態変数は縦ベクトルで、時刻に従って横方向に書き込み)
		std::tie(y2n(1,i), y2n(2,i), y2n(3,i)) = Sys2a.GetNextOutput3();// 次サンプルの出力を先取りして取得
	}
	MatFile1.Save("t2", t2);	// 時刻ベクトルをMATファイルとして保存
	MatFile1.Save("y2", y2);	// 出力応答ベクトルをMATファイルとして保存
	MatFile1.Save("y2n", y2n);	// 出力応答ベクトルをMATファイルとして保存
	//
	constexpr double Ts2b = 100e-3;	// [s] サンプリング周期
	ArcsMat<3,3> A2b = {
		   0,    1,    0,
		   0,    0,    1,
		-2.5,   -2, -1.5
	};
	ArcsMat<3,1> b2b = {
		0,
		0,
		1
	};
	ArcsMat<1,3> c2b = { -1.5, -1, -0.5 };
	ArcsMat<1,1> d2b = { 2 };
	ArcsControl::StateSpace<3,1,1> Sys2b(A2b, b2b, c2b, d2b, Ts2b);	// 連続系状態空間モデル 直達項有り
	//
	// ↓ 試しに簡易的なシミュレーションで応答計算 ↓
	ArcsMat<1,Nsim> t2b, y2b;			// 時刻ベクトルと出力ベクトル
	for(size_t i = 1; i <= Nsim; ++i){
		t2b(1,i) = Ts2b*(i - 1);		// [s] 時刻
		Sys2b.SetInput1(1);				// 単位ステップ入力
		Sys2b.Update();					// 状態更新
		y2b(1,i) = Sys2b.GetOutput1();	// 出力取得
	}
	MatFile1.Save("t2b", t2b);	// 時刻ベクトルをMATファイルとして保存
	MatFile1.Save("y2b", y2b);	// 出力応答ベクトルをMATファイルとして保存
	//
	// 旧StateSpaceSystemクラスではバグってたシステム
	constexpr ArcsMat<2,2> A2c = {
		-3.4182, 0,
		 1     , 0
	};
	constexpr ArcsMat<2,2> B2c = {
		4.4545e3, -9.0909e3,
		0       ,  0
	};
	constexpr ArcsMat<2,2> C2c = {
		1, 0,
		0, 1
	};
	ArcsControl::StateSpace<2,2,2> Sys2c(A2c, B2c, C2c, Ts2b);
	//
	// ↓ 試しに簡易的なシミュレーションで応答計算 ↓
	ArcsMat<1,Nsim> t2c;			// 時刻ベクトル
	ArcsMat<2,Nsim> y2c;			// 出力ベクトル
	for(size_t i = 1; i <= Nsim; ++i){
		t2c(1,i) = Ts2b*(i - 1);		// [s] 時刻
		Sys2c.SetInput2(1, 0);			// 入力1に単位ステップを入力
		Sys2c.Update();					// 状態更新
		y2c(1,i) = Sys2c.GetOutput(1);	// 出力1を取得
		y2c(2,i) = Sys2c.GetOutput(2);	// 出力2を取得
	}
	MatFile1.Save("t2c", t2c);	// 時刻ベクトルをMATファイルとして保存
	MatFile1.Save("y2c", y2c);	// 出力応答ベクトルをMATファイルとして保存

	printf("◆ 連続系伝達関数\n");
	ArcsMat<1,1> num1 = {9};			// 分子係数ベクトル ______9_______
	ArcsMat<3,1> den1 = {1, 1.5, 9};	// 分母係数ベクトル s^2 + 1.5s + 9  ←という意味
	constexpr double Ts3 = 100e-3;		// [s] サンプリング周期
	ArcsControl::TransFunc<0,2> Sys3(num1, den1, Ts3);	// 伝達関数 (0次/2次のシステム) (宣言と同時に係数を設定する場合)
	ArcsControl::TransFunc<0,2> Sys3a;					// 伝達関数 (宣言のみで…
	Sys3a.SetSystem(num1, den1, Ts3);					// 後から係数を設定する場合)
	//
	// ↓ 試しに簡易的なシミュレーションで応答計算 ↓
	ArcsMat<1,Nsim> t3;					// 連続系時刻ベクトル
	ArcsMat<1,Nsim> y3, y3n;			// 出力応答ベクトル
	for(size_t i = 1; i <= Nsim; ++i){
		t3(1,i) = Ts3*(i - 1);			// [s] 時刻
		Sys3a.SetInput(1);				// 入力に単位ステップを与える
		Sys3a.Update();					// 状態更新
		y3(1,i)  = Sys3a.GetOutput();	// 出力取得
		y3n(1,i) = Sys3a.GetNextOutput();	// 次サンプルの出力を先取りして取得
	}
	MatFile1.Save("t3", t3);	// 時刻ベクトルをMATファイルとして保存
	MatFile1.Save("y3", y3);	// 出力応答ベクトルをMATファイルとして保存
	MatFile1.Save("y3n", y3n);	// 出力応答ベクトルをMATファイルとして保存
	//
	ArcsMat<4,1> num2 = {4, 5, 6, 7};	// 分子係数ベクトル  (4s^3 + 5s^2 + 6s + 7)
	ArcsMat<4,1> den2 = {2, 3, 4, 5};	// 分母係数ベクトル /(2s^3 + 3s^2 + 4s + 5)  ←という意味
	ArcsControl::TransFunc<3,3> Sys4(num2, den2, Ts3);	// 伝達関数 (3次/3次のシステム, つまり直達項有り)
	//
	// ↓ 試しに簡易的なシミュレーションで応答計算 ↓
	ArcsMat<1,Nsim> t4, y4;				// 時刻ベクトルと出力ベクトル
	for(size_t i = 1; i <= Nsim; ++i){
		t4(1,i) = Ts3*(i - 1);			// [s] 時刻
		y4(1,i) = Sys4.GetResponse(1);	// ステップ応答計算 (入力→状態更新→出力取得を一括実行)
	}
	MatFile1.Save("t4", t4);	// 時刻ベクトルをMATファイルとして保存
	MatFile1.Save("y4", y4);	// 出力応答ベクトルをMATファイルとして保存

	printf("◆ 極配置法による状態オブザーバゲイン設計\n");
	constexpr ArcsMat<3,3> Ap1 = {	// プラントのシステム行列
		-1, -2, -9,
     	 0, -1, -7,
    	-2,  6, -1 
	};
	constexpr ArcsMat<3,1> bp1 = { 1, 0, 0 };
	constexpr ArcsMat<1,3> cp1 = { 1, 0, 0 };
	dispf(Ap1, "% .15e");
	dispf(bp1, "% .15e");
	dispf(cp1, "% .15e");
	const ArcsMat<3,1,std::complex<double>> p1 = { -5.0 + 0.0i, -5.0 + 0.0i, -5.0 + 0.0i };	// [rad/s] オブザーバの極(推定帯域)
	ArcsMat<3,1> kov1;
	ArcsControl::ObserverPlace(Ap1, bp1, cp1, p1, kov1);	// オブザーバゲインの計算 (引数渡し版)
	kov1 = ArcsControl::ObserverPlace(Ap1, bp1, cp1, p1); 	// オブザーバゲインの計算 (戻り値返し版)
	dispf(kov1, "% .15e");
	constexpr ArcsMat<4,4> Ap2 = {	// 2慣性系プラントのシステム行列 (x = [ωl, θs, ωm, τl]^T, u = iq, y = ωm)
		-Dl/Jl,  Ks/Jl		,  0		, -1.0/Jl,
		-1    ,	 0			,  1.0/Rg	,  0     ,
		0	  ,	-Ks/(Jm*Rg)	, -Dm/Jm	,  0     ,
		0	  ,  0			,  0		,  0	 
	};
	constexpr ArcsMat<4,1> bp2 = {
		0,
		0,
		Kt/Jm,
		0
	};
	constexpr ArcsMat<1,4> cp2 = {0, 0, 1, 0};
	dispf(Ap2, "% .15e");
	dispf(bp2, "% .15e");
	dispf(cp2, "% .15e");
	const double g = 300;	// [rad/s] オブザーバ推定帯域
	const ArcsMat<4,1,std::complex<double>> p2 = { -g + 0.0i, -g + 0.0i, -g + 0.0i, -g + 0.0i };	// [rad/s] オブザーバの極(推定帯域)
	ArcsMat<4,1> kov2 = ArcsControl::ObserverPlace(Ap2, bp2, cp2, p2); 	// オブザーバゲインの計算 (戻り値返し版)
	dispf(kov2, "% .15e");
	// 文字式で解析的に解いた場合との比較
	const double kov21 = -(Jm*Rg*(Dl - 2.0*Jl*g)*(Dl*Dl - 2.0*Dl*Jl*g + 2.0*Jl*Jl*g*g - 2.0*Ks*Jl))/(Jl*Jl*Jl*Ks);
	const double kov22 = (- Jm*Dl*Dl*Rg*Rg + 4.0*Jm*Dl*Jl*Rg*Rg*g - 6.0*Jm*Jl*Jl*Rg*Rg*g*g + Ks*Jl*Jl + Jm*Ks*Jl*Rg*Rg)/(Jl*Jl*Ks*Rg);
	const double kov23 = -(Dl*Jm + Dm*Jl - 4.0*Jl*Jm*g)/(Jl*Jm);
	const double kov24 = -(Jl*Jm*Rg*g*g*g*g)/Ks;
	printf("k1 = % .15e, k2 = % .15e, k3 = % .15e, k4 = % .15e\n\n", kov21, kov22, kov23, kov24);

	printf("◆ 状態オブザーバの状態方程式係数の自動計算\n");
	const double gov1 = 5;	// [rad/s] オブザーバ推定帯域
	const ArcsMat<3,1,std::complex<double>> pov1 = { -gov1 + 0.0i, -gov1 + 0.0i, -gov1 + 0.0i };	// [rad/s] オブザーバの極
	ArcsMat<3,3> Ao1, Co1;
	ArcsMat<3,2> Bo1;
	ArcsControl::StateObserver(Ap1, bp1, cp1, pov1, Ao1, Bo1, Co1);				// オブザーバ状態方程式係数の計算 (引数渡し版)
	std::tie(Ao1, Bo1, Co1) = ArcsControl::StateObserver(Ap1, bp1, cp1, pov1);	// オブザーバ状態方程式係数の計算 (戻り値渡し版)
	dispf(Ao1, "% .15e");
	dispf(Bo1, "% .15e");
	dispf(Co1, "% .15e");

	return EXIT_SUCCESS;	// 正常終了
}

