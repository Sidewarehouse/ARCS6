//! @file ArcsVarMatrix.hh
//! @brief ArcsVarMatrix: 可変行列演算クラス
//!
//! ArcsVarMat: 可変サイズの行列に関係する簡単な演算を実行するクラス
//! ・ArcsMatのヒープ領域版
//! ・ヒープ領域を使うためArcsMatに比べて低速
//!
//! @date 2026/12/30
//! @author Yokokura, Yuki
//
// Copyright (C) 2011-2026 Yokokura, Yuki
// MIT License. For details, see the LICENSE file.
//

#ifndef ARCSVARMATRIX
#define ARCSVARMATRIX

#include <string>
#include <cmath>
#include <cassert>
#include <vector>
#include <complex>
#include <cstdint>
#include <algorithm>
#include <cstdlib>
#include <initializer_list>
#include <limits>
#include <type_traits>
#include <utility>

// ARCS組込み用マクロ
#ifdef ARCS_IN
	// ARCSに組み込まれる場合
	#include "ARCSassert.hh"
#else
	// ARCSに組み込まれない場合
	#define arcs_assert(a) (assert(a))
#endif

#include "ArcsMatrix.hh"

// ARCS名前空間
namespace ARCS {

// ArcsVarMatrixメタ関数定義
namespace ArcsVarMatrix {
	// 整数・実数型チェック用メタ関数
	template<typename TT> struct IsIntFloatV {
		static constexpr bool value = std::is_integral<TT>::value | std::is_floating_point<TT>::value;
	};
	template<typename TT> inline constexpr bool IsIntFloat = IsIntFloatV<TT>::value;

	// 複素数型チェック用メタ関数
	template<typename TT> struct IsComplexV : std::false_type {};
	template<> struct IsComplexV<std::complex<double>> : std::true_type {};
	template<> struct IsComplexV<std::complex<float>> : std::true_type {};
	template<> struct IsComplexV<std::complex<long>> : std::true_type {};
	template<> struct IsComplexV<std::complex<int>> : std::true_type {};
	template<typename TT> inline constexpr bool IsComplex = IsComplexV<TT>::value;
	
	// 対応可能型チェック用メタ関数
	template<typename TT> inline constexpr bool IsApplicable = IsIntFloatV<TT>::value | IsComplexV<TT>::value;
}

//! @brief ArcsVarMatrix: 可変行列演算クラス
//! @tparam T	データ型(デフォルトはdouble型)
template <typename T = double>
class ArcsVarMat {
	static_assert(ArcsVarMatrix::IsApplicable<T>, "ArcsVarMat: Type Error");
	private:
		// 非公開版基本定数
		static constexpr size_t ITERATION_MAX = 10000;	//!< 反復計算の最大値
		static constexpr char CMPLX_UNIT = 'i';			//!< 虚数単位記号

		// 内部処理用
		size_t M;		//!< 高さ(行数)
		size_t N;		//!< 横幅(列数)
		size_t Mindex;	//!< 縦方向カウンタ
		size_t Nindex;	//!< 横方向カウンタ

		// 行列データの実体
		// ArcsVarMatは行列の縦方向にメモリアドレスが連続しているので、縦ベクトル優先。
		std::vector<std::vector<T>> Data;	//!< データ格納用変数 配列要素の順番は Data[N列(横方向)][M行(縦方向)]
		
		//! @brief 同サイズの異型行列を列ごとに変換する
		//! @tparam R 変換元の要素型
		//! @param[in] right 変換元の行列
		template<typename R>
		constexpr void CopyElements(const ArcsVarMat<R>& right){
			static_assert(!ArcsVarMatrix::IsComplex<R> || ArcsVarMatrix::IsComplex<T>,
				"ArcsVarMat: Complex to real conversion is not allowed");
			const auto& src = right.ReadOnlyRef();
			for(size_t i = 0; i < N; ++i){
				for(size_t j = 0; j < M; ++j){
					if constexpr(ArcsVarMatrix::IsComplex<R>){
						if constexpr(ArcsVarMatrix::IsComplex<T>){
							using V = typename T::value_type;
							Data[i][j] = T(static_cast<V>(src[i][j].real()), static_cast<V>(src[i][j].imag()));
						}
					}else{
						Data[i][j] = static_cast<T>(src[i][j]);
					}
				}
			}
		}

		//! @brief ムーブ元を再代入またはResize可能な空状態にする
		constexpr void ResetAfterMove() noexcept {
			Data.clear();
			M = N = Mindex = Nindex = 0;
		}

	public:
		//! @brief コンストラクタ（零行列）
		//! @param[in] m 行列の高さ
		//! @param[in] n 行列の幅
		constexpr ArcsVarMat(const size_t m = 1, const size_t n = 1)
			: M(0), N(0), Mindex(0), Nindex(0), Data{} {
			Resize(m, n);
		}

		//! @brief コンストラクタ（初期化リスト版）
		//! @param[in] m 行列の高さ
		//! @param[in] n 行列の幅
		//! @param[in] InitList 行ごとに並べた初期値のリスト
		//! @note 全要素指定時は列方向に書き込む。不足分は零とする。
		//! @warning 要素数が M*N を超える場合はプログラムを停止する。
		constexpr ArcsVarMat(const size_t m, const size_t n, std::initializer_list<T> InitList)
			: ArcsVarMat(m, n) {
			if(InitList.size() > M*N){
				arcs_assert(InitList.size() <= M*N);
				std::abort();
			}
			if(InitList.size() == M*N){
				const T* ListVal = InitList.begin();
				for(size_t i = 0; i < N; ++i){
					for(size_t j = 0; j < M; ++j) Data[i][j] = ListVal[j*N + i];
				}
			}else{
				size_t Ni = 0, Mi = 0;
				for(const auto& value : InitList){
					Data[Ni][Mi] = value;
					if(++Ni == N){
						Ni = 0;
						++Mi;
					}
				}
			}
		}

		//! @brief コピーコンストラクタ（同型）
		//! @param[in] right コピー元の行列
		constexpr ArcsVarMat(const ArcsVarMat& right)
			: M(right.M), N(right.N), Mindex(0), Nindex(0), Data(right.Data) {}

		//! @brief 異型行列の変換コンストラクタ（右辺値も受け取る）
		//! @tparam R 変換元の行列の要素型
		//! @param[in] right 変換元の行列
		template<typename R>
		constexpr ArcsVarMat(const ArcsVarMat<R>& right)
			: M(0), N(0), Mindex(0), Nindex(0), Data{} {
			if(right.GetHeight() != 0) Resize(right.GetHeight(), right.GetWidth());
			CopyElements(right);
		}

		//! @brief ムーブコンストラクタ
		//! @param[in,out] right ムーブ元の行列（移動後は空状態）
		constexpr ArcsVarMat(ArcsVarMat&& right) noexcept
			: M(right.M), N(right.N), Mindex(0), Nindex(0), Data(std::move(right.Data)) {
			right.ResetAfterMove();
		}

		//! @brief 行列コピー代入演算子（同型）。サイズを右辺に合わせる。
		//! @param[in] right コピー元の行列
		//! @return 代入後の自分自身への参照
		constexpr ArcsVarMat& operator=(const ArcsVarMat& right){
			if(this == &right) return *this;
			if(M != right.M || N != right.N) return *this = ArcsVarMat(right);
			Data = right.Data;
			return *this;
		}

		//! @brief 行列コピー代入演算子（異型）。サイズを右辺に合わせる。
		//! @tparam R 変換元の行列の要素型
		//! @param[in] right 変換元の行列
		//! @return 代入後の自分自身への参照
		template<typename R>
		constexpr ArcsVarMat& operator=(const ArcsVarMat<R>& right){
			if(M != right.GetHeight() || N != right.GetWidth()) return *this = ArcsVarMat(right);
			CopyElements(right);
			return *this;
		}

		//! @brief 行列ムーブ代入演算子。サイズを右辺に合わせる。
		//! @param[in,out] right ムーブ元の行列（自己代入を除き移動後は空状態）
		//! @return 代入後の自分自身への参照
		constexpr ArcsVarMat& operator=(ArcsVarMat&& right) noexcept {
			if(this == &right) return *this;
			Data = std::move(right.Data);
			M = right.M;
			N = right.N;
			Mindex = Nindex = 0;
			right.ResetAfterMove();
			return *this;
		}

		//! @brief 縦ベクトル添字演算子(縦ベクトルのm番目の要素の値を返す。x = A(m,1)と同じ意味)
		//!        備考：ArcsVarMatは縦ベクトル優先なので、横ベクトル添字演算子は無い。
		//! @param[in]	m	縦方向の要素番号( "1" 始まり)
		//! @return	要素の値
		constexpr T operator[](const size_t m) const{
			arcs_assert(N == 1);		// 縦ベクトルチェック
			return Data[0][m - 1];
		}
		
		//! @brief 縦ベクトル添字演算子(縦ベクトルのm番目の要素に値を設定する。A(m,1) = xと同じ意味)
		//!        備考：ArcsVarMatは縦ベクトル優先なので、横ベクトル添字演算子は無い。
		//! @param[in]	m	縦方向の要素番号( "1" 始まり)
		//! @return	設定後の縦ベクトル
		constexpr T& operator[](const size_t m){
			arcs_assert(N == 1);		// 縦ベクトルチェック
			return Data[0][m - 1];
		}

		//! @brief 行列括弧演算子(行列の(m,n)要素の値を返す。サイズチェック無し版)
		//! @param[in]	m	m行目(縦方向の位置)
		//! @param[in]	n	n列目(横方向の位置)
		//! @return	要素の値
		constexpr T operator()(const size_t m, const size_t n) const{
			return Data[n - 1][m - 1];
		}
		
		//! @brief 行列括弧演算子(行列の(m,n)要素に値を設定する。サイズチェック無し版)
		//! @param[in]	m	m行目(縦方向の位置)
		//! @param[in]	n	n列目(横方向の位置)
		//! @return	設定後の行列
		constexpr T& operator()(const size_t m, const size_t n){
			return Data[n - 1][m - 1];
		}
		
		//! @brief 行列括弧演算子(行列の(m,n)要素の値を返す。サイズチェック可能版)
		//! @param[in]	m	m行目(縦方向の位置)
		//! @param[in]	n	n列目(横方向の位置)
		//! @param[in]	chk	サイズチェックフラグ true = サイズチェックする, false = サイズチェックしない
		//! @return	要素の値
		constexpr T operator()(const size_t m, const size_t n, const bool chk) const{
			if(chk == true){
				arcs_assert(0 < m && m <= M);
				arcs_assert(0 < n && n <= N);
			}
			return Data[n - 1][m - 1];
		}
		
		//! @brief 行列括弧演算子(行列の(m,n)要素に値を設定する。サイズチェック可能版)
		//! @param[in]	m	m行目(縦方向の位置)
		//! @param[in]	n	n列目(横方向の位置)
		//! @param[in]	chk	サイズチェックフラグ true = サイズチェックする, false = サイズチェックしない
		//! @return	設定後の行列
		constexpr T& operator()(const size_t m, const size_t n, const bool chk){
			if(chk == true){
				arcs_assert(0 < m && m <= M);
				arcs_assert(0 < n && n <= N);
			}
			return Data[n - 1][m - 1];
		}

		//! @brief 単項プラス演算子
		//! @return 結果
		constexpr ArcsVarMat<T> operator+(void) const{
			ArcsVarMat<T> ret;
			//for(size_t i = 1; i <= N; ++i){
			//	for(size_t j = 1; j <= M; ++j) ret(j,i) = (*this)(j,i);
				// 上記は次とほぼ同等→ ret.Data[i][j] = Data[i][j];
			//}
			ret.Data = Data;
			return ret;
		}
		
		//! @brief 単項マイナス演算子
		//! @return 結果
		constexpr ArcsVarMat<T> operator-(void) const{
			ArcsVarMat<T> ret;
			for(size_t i = 1; i <= N; ++i){
				for(size_t j = 1; j <= M; ++j) ret(j,i) = -(*this)(j,i);
				// 上記は次とほぼ同等→ ret.Data[i][j] = -Data[i][j];
			}
			return ret;
		}

		//! @brief 行列サイズを変更する関数
		//! @param	m	行列の高さ
		//! @param	n	行列の幅
		//! @note 変更前後の共通部分を保持し、新しい要素は零で初期化する。
		//! @warning サイズが零の場合や要素数がsize_tの範囲を超える場合は停止する。
		constexpr void Resize(const size_t m, const size_t n){
			if(m == 0 || n == 0 || m > std::numeric_limits<size_t>::max()/n){
				arcs_assert(false);
				std::abort();
			}
			if(M == m && N == n) return;

			// 全列の確保が成功するまで元の行列を保持する
			std::vector<std::vector<T>> next(n);
			for(size_t i = 0; i < n; ++i){
				next[i].resize(m);
				if(i < N) std::copy_n(Data[i].begin(), std::min(M, m), next[i].begin());
			}
			Data.swap(next);
			M = m;
			N = n;
			Mindex = Nindex = 0;
		}

		//! @brief 行列要素の各メモリアドレスを表示する関数
		constexpr void DispAddress(void) const{
			if(__builtin_constant_p(Data) == true) return;	// コンパイル時には処理を行わない

			printf("Mem addr of matrix:\n");
			for(size_t j = 0; j < M; ++j){
				printf("[ ");
				for(size_t i = 0; i < N; ++i){
					printf("%p ", &(Data[i][j]));
				}
				printf("]\n");
			}
			printf("\n");
		}

		//! @brief 行列の要素を表示
		//! @param[in] format	表示形式 (%1.3e とか %5.3f とか printfと同じ)
		constexpr void Disp(const std::string& format = "% g") const{
			if(__builtin_constant_p(Data) == true) return;	// コンパイル時には処理を行わない

			for(size_t j = 0; j < M; ++j){
				printf("[ ");
				for(size_t i = 0; i < N; ++i){
					// データ型によって表示方法を変える
					if constexpr(ArcsVarMatrix::IsComplex<T>){
						// 複素数型の場合
						// 実数部の表示
						printf(format.c_str(), Data[i][j].real());
						// 虚数部の表示
						if(0.0 <= Data[i][j].imag()){
							printf(" +");
						}else{
							printf(" -");
						}
						printf( format.c_str(), std::abs(Data[i][j].imag()) );
						printf("%c", CMPLX_UNIT);
					}else{
						// それ以外の場合
						printf(format.c_str(), Data[i][j]);
					}
					printf(" ");
				}
				printf("]\n");
			}
			printf("\n");
		}
		
		//! @brief 行列のサイズを表示
		constexpr void DispSize(void) const{
			if(__builtin_constant_p(Data) == true) return;	// コンパイル時には処理を行わない

			printf("[ Height: %zu  x  Width: %zu ]\n\n", M, N);
		}
		
		//! @brief 行列の高さ(行数)を返す関数
		//! @return 行列の幅
		constexpr size_t GetHeight(void) const{
			return M;
		}
		
		//! @brief 行列の幅(列数)を返す関数
		//! @return 行列の幅
		constexpr size_t GetWidth(void) const{
			return N;
		}
		
		//! @brief 行列要素に値を設定する関数
		//! @tparam	T1, T2	要素の型
		//! @param[in]	u1	要素1の値
		//! @param[in]	u2	要素2以降の値
		template<typename T1, typename... T2>				// 可変長引数テンプレート
		constexpr void Set(const T1& u1, const T2&... u2){	// 再帰で順番に可変長引数を読み込んでいく
			static_assert(ArcsVarMatrix::IsApplicable<T1>, "ArcsMat: Type Error");	// 対応可能型チェック
			arcs_assert(Mindex < M);		// 縦方向カウンタが高さ以内かチェック
			arcs_assert(Nindex < N);		// 横方向カウンタが幅以内かチェック
			Data[Nindex][Mindex] = static_cast<T>(u1);	// キャストしてから行列の要素を埋める
			Nindex++;			// 横方向カウンタをインクリメント
			if(Nindex == N){	// 横方向カウンタが最後まで行き着いたら，
				Nindex = 0;		// 横方向カウンタを零に戻して，
				Mindex++;		// その代わりに，縦方向カウンタをインクリメント
			}
			Set(u2...);			// 自分自身を呼び出す(再帰)
		}
		constexpr void Set(){
			// 再帰の最後に呼ばれる関数
			Nindex = 0;	// すべての作業が終わったので，
			Mindex = 0;	// 横方向と縦方向カウンタを零に戻しておく
		}
		
		//! @brief 行列要素から値を読み込む関数
		//! @tparam	T1, T2	要素の型
		//! @param[in]	u1	要素1の値
		//! @param[in]	u2	要素2以降の値
		template<typename T1, typename... T2>	// 可変長引数テンプレート
		constexpr void Get(T1& u1, T2&... u2){	// 再帰で順番に可変長引数を読み込んでいく
			static_assert(ArcsVarMatrix::IsApplicable<T1>, "ArcsMat: Type Error");	// 対応可能型チェック
			arcs_assert(Mindex < M);		// 縦方向カウンタが高さ以内かチェック
			arcs_assert(Nindex < N);		// 横方向カウンタが幅以内かチェック
			u1 = static_cast<T1>(Data[Nindex][Mindex]);	// 行列の要素からキャストして読み込み
			Nindex++;			// 横方向カウンタをインクリメント
			if(Nindex == N){	// 横方向カウンタが最後まで行き着いたら，
				Nindex = 0;		// 横方向カウンタを零に戻して，
				Mindex++;		// その代わりに，縦方向カウンタをインクリメント
			}
			Get(u2...);			// 自分自身を呼び出す(再帰)
		}
		constexpr void Get(){
			// 再帰の最後に呼ばれる関数
			Nindex = 0;	// すべての作業が終わったので，
			Mindex = 0;	// 横方向と縦方向カウンタを零に戻しておく
		}
		
		//! @brief すべての要素を指定した値で埋める関数
		//! @tparam	R	要素の型
		//! @param[in] u 埋める値
		template<typename R>
		constexpr void FillAll(const R& u){
			static_assert(ArcsVarMatrix::IsApplicable<R>, "ArcsMat: Type Error");	// 対応可能型チェック
			for(size_t i = 0; i < N; ++i){
				for(size_t j = 0; j < M; ++j){
					// 型の種類によって値埋め処理を変更
					if constexpr(ArcsVarMatrix::IsIntFloat<R> && ArcsVarMatrix::IsIntFloat<T>){
						// 「整数・浮動小数点型 → 整数・浮動小数点型」の値埋め処理
						Data[i][j] = static_cast<T>(u);
					}else if constexpr(ArcsVarMatrix::IsIntFloat<R> && ArcsVarMatrix::IsComplex<T>){
						// 「整数・浮動小数点型 → 複素数型」の値埋め処理
						Data[i][j].real(u);
						Data[i][j].imag(0);
					}else if constexpr(ArcsVarMatrix::IsComplex<R> && ArcsVarMatrix::IsComplex<T>){
						// 「複素数型 → 複素数型」の値埋め処理
						Data[i][j] = static_cast<T>(u);
					}else{
						// 値埋め不能の場合の処理
						arcs_assert(false);	// 変換不能、もしここに来たら問答無用でAssertion Failed
					}
				}
			}
		}

		//! @brief std:arrayの2次元配列データをそのまま返す関数
		//! @return	2次元vectorコンテナ
		constexpr std::vector<std::vector<T>> GetData(void) const{
			return Data;
		}

		//! @brief std:arrayの2次元配列データの読み込み専用の参照を返す関数
		//! @return	2次元vectorコンテナの参照
		constexpr const std::vector<std::vector<T>>& ReadOnlyRef(void) const{
			return Data;
		}

		//! @brief ArcsMatのサイズに合わせて全要素を読み込む関数
		//! @param[in] src 読み込み元の固定サイズ行列
		template<size_t H, size_t W, typename R>
		constexpr void LoadMatrix(const ArcsMat<H, W, R>& src){
			Resize(H, W);
			const auto& data = src.ReadOnlyRef();
			for(size_t i = 0; i < W; ++i){
				for(size_t j = 0; j < H; ++j){
					Data[i][j] = static_cast<T>(data[i][j]);
				}
			}
		}

		//! @brief 同じサイズのArcsMatに全要素を書き出す関数
		//! @param[out] dst 書き込み先の固定サイズ行列
		template<size_t H, size_t W, typename R>
		constexpr void StoreMatrix(ArcsMat<H, W, R>& dst) const{
			if(M != H || N != W){
				arcs_assert(false);
				return;
			}
			for(size_t i = 0; i < W; ++i){
				for(size_t j = 0; j < H; ++j){
					dst(j + 1, i + 1) = static_cast<R>(Data[i][j]);
				}
			}
		}

};

}

#endif
