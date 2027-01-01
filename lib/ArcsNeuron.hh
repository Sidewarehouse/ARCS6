//! @file ArcsNeuron.hh
//! @brief 深層学習クラス
//!
//! 深層学習クラス（試作実装中）
//!
//! @date 2025/12/31
//! @author Yokokura, Yuki
//
// Copyright (C) 2011-2025 Yokokura, Yuki
// MIT License. For details, see the LICENSE file.

#ifndef ARCSNEURON
#define ARCSNEURON

#include <cassert>
#include <array>
#include <algorithm>
#include <cstdio>
#include <stdexcept>

// ARCS組込み用マクロ
#ifdef ARCS_IN
	// ARCSに組み込まれる場合
	#include "ARCSassert.hh"
	#include "ARCSeventlog.hh"
#else
	// ARCSに組み込まれない場合
	#define arcs_assert(a) (assert(a))
	#define PassedLog()
	#define EventLog(a)
	#define EventLogVar(a)
#endif

#include "ArcsMatrix.hh"

namespace ARCS {	// ARCS名前空間

template <typename T> class ArcsNeu;	// 前方宣言

// ArcsNeuronメタ関数定義
namespace ArcsNeuron {
	// 整数・実数型チェック用メタ関数
	template<typename T> struct IsIntFloatV {
		static constexpr bool value = std::is_integral<T>::value | std::is_floating_point<T>::value;
	};
	template<typename T> inline constexpr bool IsIntFloat = IsIntFloatV<T>::value;
}

// ArcsNeuron名前空間
namespace ArcsNeuron {
	//! @brief 自動微分演算の定義
	enum class AutoDiffOperator {
		ANE_NONE,	//!< 無し
		ANE_ADD,	//!< 加算
		ANE_MULT,	//!< 乗算
		ANE_RELU,	//!< ReLU活性化関数
	};
	
	//! @brief VSMに保持する一つの順伝播値と、その値に対する累積勾配
	//! @tparam T 順伝播値と勾配のデータ型
	template<typename T = double>
	struct ArcsNeuVar {
		T value;	//!< 順伝播時の値。再代入後も逆伝播用に保持する
		T grad;	//!< この実体を使う全経路からの勾配の和
	};

	//! @brief ADSMの1演算。入出力はすべて同じVSM内の実体を指す。
	//! @tparam T 順伝播値と勾配のデータ型
	template<typename T = double>
	struct AutoDiffData {
		using Var = ArcsNeuVar<T>;
		AutoDiffOperator Operator;	//!< 順伝播の演算種別
		void (*ForwardOperator)(const Var*, const Var*, Var*);	//!< 左入力、右入力、出力の順に受け取る順伝播関数
		void (*BackwardOperator)(const Var*, Var*, Var*);	//!< 出力、左入力、右入力の順に受け取る逆伝播関数
		Var* u1;	//!< 第1入力の実体
		Var* u2;	//!< 単項演算ではnullptr
		Var* y;	//!< 演算ごとに確保した出力の実体
	};
}

//! @brief 固定長の変数スタック(VSM)と演算履歴スタック(ADSM)を所有する勾配テープ
//! @note テープは所属するすべてのエッジ変数より長く生存させること。
//! @tparam T 順伝播値と勾配のデータ型
template<typename T = double>
class ArcsNeuStack {
	friend class ArcsNeu<T>;
	using Var = ArcsNeuron::ArcsNeuVar<T>;
	using Op = ArcsNeuron::AutoDiffOperator;
	using Record = ArcsNeuron::AutoDiffData<T>;
	static constexpr size_t MAX_OPERATION = 1024;
	// 二項演算N回の木で入力N+1個と出力N個を保持する目安。独立した入力や再代入も1枠ずつ消費する。
	static constexpr size_t MAX_VARIABLE = 2*MAX_OPERATION + 1;
	std::array<Var, MAX_VARIABLE> VarStack{};	//!< VSM。入力と全中間結果、最終出力を確保順に格納する
	std::array<Record, MAX_OPERATION> Stack{};	//!< ADSM。順伝播の実行順に記録する
	size_t VarStackCounter = 0;	//!< 次に使用するVSMの添字
	size_t StackCounter = 0;	//!< 次に使用するADSMの添字
	size_t Generation = 1;	//!< ClearStack() ごとに更新するテープの世代

	//! @brief 入力または演算結果の実体を確保し、勾配を0にする。
	//! @param[in] value 保存する順伝播値
	//! @return 次の ClearStack() まで有効な変数実体へのポインタ
	//! @throws std::out_of_range VSMに空きがない場合
	Var* Allocate(const T& value){
		auto& v = VarStack.at(VarStackCounter);
		v = {value, T{}};
		++VarStackCounter;
		return &v;
	}

	//! @brief 出力先を確定してから演算を記録する。容量超過時は件数を変更しない。
	//! @param[in] record 演算種別、逆伝播関数、入力を設定した記録。出力は本関数で設定する。
	//! @return ADSMの出力と同じVSM上のポインタ
	//! @throws std::out_of_range ADSMまたはVSMに空きがない場合
	Var* Push(Record record){
		// ADSMの空きを先に確認し、記録できない演算がVSMを消費するのを防ぐ。
		auto& entry = Stack.at(StackCounter);
		record.y = Allocate(T{});
		// 初回も反復時と同じ関数で計算し、式の評価直後から結果を参照できるようにする。
		record.ForwardOperator(record.u1, record.u2, record.y);
		entry = record;
		++StackCounter;
		return record.y;
	}

	public:
		//! @brief 両スタックを空にし、最初の世代から記録を開始する。
		ArcsNeuStack() = default;
		// VSM内のアドレスを固定するため、コピーとムーブを禁止する。
		ArcsNeuStack(const ArcsNeuStack&) = delete;
		ArcsNeuStack(ArcsNeuStack&&) = delete;
		ArcsNeuStack& operator=(const ArcsNeuStack&) = delete;
		ArcsNeuStack& operator=(ArcsNeuStack&&) = delete;

		//! @brief 記録済みの演算を順方向に実行し、VSM上の中間値と出力値を更新する。
		//! @details SetValue() で入力を更新した後に呼ぶ。履歴と変数の追加は行わない。
		//! @note 勾配は保持する。独立した逆伝播の前に ClearGradient() を呼ぶこと。
		void CalcForward(){
			for(size_t i = 0; i < StackCounter; ++i){
				const auto& r = Stack[i];
				r.ForwardOperator(r.u1, r.u2, r.y);
			}
		}

		//! @brief ADSMを逆順にたどって各入力の勾配を累積する。
		//! @note 独立した逆伝播を行う前に ClearGradient() で全勾配を消去し、出力に SetGradient() で初期勾配を与える。
		void CalcBackward(){
			for(size_t i = StackCounter; i > 0; --i){
				const auto& r = Stack[i-1];
				r.BackwardOperator(r.y, r.u1, r.u2);
			}
		}

		//! @brief 履歴と値を保持したまま、未使用の入力を含む全変数の勾配を消去する。
		void ClearGradient(){
			for(size_t i = 0; i < VarStackCounter; ++i) VarStack[i].grad = T{};
		}

		//! @brief ADSMとVSMを空にして領域を再利用する。
		//! @warning 以前の変数は無効になる。再利用する場合は値を代入し直すこと。
		//! @details 使用件数のみをリセットし、同じアドレスの新旧の変数を世代番号で区別する。
		void ClearStack() noexcept {
			StackCounter = VarStackCounter = 0;
			++Generation;
		}

		//! @brief 指定した演算の表示名を返す。
		//! @param[in] index 記録済みの演算の添字（先頭は0）
		//! @return 演算名の文字列リテラル。未定義の演算には "N/A" を返す。
		//! @throws std::out_of_range 添字が配列容量以上の場合
		const char* GetOperatorName(size_t index) const {
			switch(Stack.at(index).Operator){
				case Op::ANE_ADD: return "+";
				case Op::ANE_MULT: return "*";
				case Op::ANE_RELU: return "ReLU";
				default: return "N/A";
			}
		}

		//! @brief ADSMの各演算の入出力アドレスを表示する。
		void DispStack() const {
			printf("<ADSM>\n");
			for(size_t i = 0; i < StackCounter; ++i){
				const auto& r = Stack[i];
				printf("%5zu: %p %s %p -> %p\n", i, (void*)r.u1, GetOperatorName(i), (void*)r.u2, (void*)r.y);
			}
		}

		//! @brief VSM上のアドレス、値、勾配を確保順に表示する。
		void DispVarStack() const {
			printf("<VSM>\n");
			for(size_t i = 0; i < VarStackCounter; ++i){
				const auto& v = VarStack[i];
				printf("%5zu: [%p] val = %g, grad = %g\n", i, (const void*)&v, double(v.value), double(v.grad));
			}
		}

		//! @brief 逆伝播の順序を表示する。
		void DispBackwardCalc() const {
			for(size_t n = StackCounter; n > 0; --n){
				const auto& r = Stack[n-1];
				printf("%5zu: %p -(%s)-> %p, %p\n", n-1, (void*)r.y, GetOperatorName(n-1), (void*)r.u1, (void*)r.u2);
			}
		}
};

//! @brief VSM上の変数を参照するエッジ変数
//! @details コピーは同じ実体を参照する。数値代入は新しい実体を作り、過去の値を保存する。
//! @tparam T 順伝播値と勾配のデータ型
template<typename T = double>
class ArcsNeu {
	using Var = ArcsNeuron::ArcsNeuVar<T>;
	using Op = ArcsNeuron::AutoDiffOperator;
	ArcsNeuStack<T>* AutoDiffStack = nullptr;	//!< 変数実体を所有するテープ
	Var* Variable = nullptr;	//!< VSM上の実体への非所有ポインタ
	size_t Generation = 0;	//!< 変数実体を取得した時点の世代

	//! @brief 演算結果の実体を追加確保せず、現在の世代の参照を作る。
	//! @param[in] gt 演算を記録したテープ
	//! @param[in] v 同じテープの Push() が返した出力先
	ArcsNeu(ArcsNeuStack<T>* gt, Var* v)
		: AutoDiffStack(gt), Variable(v), Generation(gt->Generation) {}

	//! @brief VSMを参照する前に初期化状態と世代を確認する。
	//! @return 現在参照している変数実体へのポインタ
	//! @throws std::logic_error 未初期化または ClearStack() により無効になった場合
	Var* GetVar() const {
		if(!Variable || Generation != AutoDiffStack->Generation)
			throw std::logic_error("ArcsNeu: uninitialized or cleared variable");
		return Variable;
	}

	//! @brief 二項演算で異なるテープの変数が混在するのを防ぐ。
	//! @param[in] right 右オペランド
	//! @return 検証済みの右入力の実体へのポインタ
	//! @throws std::logic_error テープが異なる場合、または右入力が無効な場合
	Var* Input(const ArcsNeu& right) const {
		if(AutoDiffStack != right.AutoDiffStack)
			throw std::logic_error("ArcsNeu: different gradient tapes");
		return right.GetVar();
	}

	//! @brief 加算の順伝播
	//! @param[in] a 左入力
	//! @param[in] b 右入力
	//! @param[out] y 和の格納先。勾配は変更しない。
	static void forward_add(const Var* a, const Var* b, Var* y){
		y->value = a->value + b->value;
	}

	//! @brief 乗算の順伝播
	//! @param[in] a 左入力
	//! @param[in] b 右入力
	//! @param[out] y 積の格納先。勾配は変更しない。
	static void forward_mult(const Var* a, const Var* b, Var* y){
		y->value = a->value * b->value;
	}

	//! @brief ReLUの順伝播
	//! @param[in] a 活性化前の入力
	//! @param[out] y 入力値と0の大きい方の格納先
	//! @note 単項演算のため無名の第2引数には nullptr を渡す。
	static void forward_relu(const Var* a, const Var*, Var* y){
		y->value = std::max(T{}, a->value);
	}

	//! @brief 加算の逆伝播。同じ変数が両入力に現れる場合も両方の寄与を加算する。
	//! @param[in] y 和の出力勾配を保持する変数
	//! @param[in,out] a 出力勾配を加算する左入力
	//! @param[in,out] b 出力勾配を加算する右入力
	static void backward_add(const Var* y, Var* a, Var* b){
		a->grad += y->grad;
		b->grad += y->grad;
	}

	//! @brief 乗算の逆伝播。順伝播時の相手側の値を掛ける。
	//! @param[in] y 積の出力勾配を保持する変数
	//! @param[in,out] a 出力勾配と右入力値の積を勾配に加算する左入力
	//! @param[in,out] b 出力勾配と左入力値の積を勾配に加算する右入力
	static void backward_mult(const Var* y, Var* a, Var* b){
		a->grad += y->grad * b->value;
		b->grad += y->grad * a->value;
	}

	//! @brief ReLUの逆伝播。原点の微分値は0とする。
	//! @param[in] y ReLUの出力勾配を保持する変数
	//! @param[in,out] a 正の入力値の場合だけ出力勾配を加算する変数
	//! @note 共通の逆伝播関数型に合わせた無名の第3引数には nullptr を渡す。
	static void backward_relu(const Var* y, Var* a, Var*){
		if(a->value > 0) a->grad += y->grad;
	}

	public:
		//! @brief 未接続の変数を作る。数値代入の前に SetAutoDiffStack() でテープを設定する。
		ArcsNeu() = default;
		//! @brief テープだけを指定して変数を作る。初回の数値代入までVSMを消費しない。
		//! @param[in] gt 入力値と演算結果を保持するテープ
		explicit ArcsNeu(ArcsNeuStack<T>* gt) : AutoDiffStack(gt) {}

		//! @brief テープを設定する。値は次の代入時に確保する。
		//! @param[in] gt 接続先のテープ。nullptr で接続を解除する。
		//! @note この変数の参照を解除しても、以前のテープの計算履歴は残る。
		void SetAutoDiffStack(ArcsNeuStack<T>* gt){
			AutoDiffStack = gt;
			Variable = nullptr;
			Generation = 0;
		}

		//! @brief 新しい入力としてVSMに登録する。
		//! @param[in] value 新たに記録する入力値
		//! @return 新しい実体を参照する自分自身への参照
		//! @throws std::logic_error テープが未設定の場合
		//! @throws std::out_of_range VSMに空きがない場合
		ArcsNeu& operator=(const T& value){
			if(!AutoDiffStack) throw std::logic_error("ArcsNeu: no gradient tape");
			Variable = AutoDiffStack->Allocate(value);
			Generation = AutoDiffStack->Generation;
			return *this;
		}

		//! @brief 加算。左右の一時オブジェクトの寿命に依存しない。
		//! @param[in] right 同じテープに属する右入力
		//! @return 和を保持する新しい実体を参照する変数
		ArcsNeu operator+(const ArcsNeu& right) const {
			auto a = GetVar();
			auto b = Input(right);
			return {AutoDiffStack, AutoDiffStack->Push({Op::ANE_ADD, forward_add, backward_add, a, b, nullptr})};
		}

		//! @brief 乗算の結果を新しい変数として記録する。
		//! @param[in] right 同じテープに属する右入力
		//! @return 積を保持する新しい実体を参照する変数
		ArcsNeu operator*(const ArcsNeu& right) const {
			auto a = GetVar();
			auto b = Input(right);
			return {AutoDiffStack, AutoDiffStack->Push({Op::ANE_MULT, forward_mult, backward_mult, a, b, nullptr})};
		}

		//! @brief ReLUの結果を新しい変数として記録する。
		//! @param[in] input 活性化前の変数
		//! @return 入力値と0の大きい方を保持する変数
		static ArcsNeu ReLU(const ArcsNeu& input){
			auto a = input.GetVar();
			auto gt = input.AutoDiffStack;
			return {gt, gt->Push({Op::ANE_RELU, forward_relu, backward_relu, a, nullptr, nullptr})};
		}

		//! @brief 既存のVSM上の値を更新し、演算履歴と勾配を保持する。
		//! @param[in] value 次の順伝播に使用する入力値または学習パラメータ
		//! @details 数値代入と異なり、同じ実体を参照するコピーにも変更が反映される。
		//! @warning 順伝播から逆伝播の間は値を変更しないこと。演算結果は次の順伝播で上書きされる。
		//! @throws std::logic_error 未初期化または ClearStack() により無効になった場合
		void SetValue(const T& value){ GetVar()->value = value; }

		//! @brief 逆伝播の開始勾配を設定する。
		//! @param[in] grad 現在の勾配を置き換える値。出力自身の微分を求める場合は1を指定する。
		void SetGradient(const T& grad){ GetVar()->grad = grad; }
		//! @brief 参照中の変数の勾配を0にする。
		void ClearGradient(){ SetGradient(T{}); }
		//! @brief 順伝播値を取得する。
		//! @return 現在参照している順伝播値のコピー
		T GetValue() const { return GetVar()->value; }
		//! @brief 累積勾配を取得する。
		//! @return 現在参照している実体に累積された勾配のコピー
		T GetGradient() const { return GetVar()->grad; }

		//! @brief 変数の値と勾配を表示する。
		//! @param[in] name 値と勾配の前に表示する変数名
		void Disp(const char* name = "") const {
			printf("%s: val = %g, grad = %g\n", name, double(GetValue()), double(GetGradient()));
		}
		//! @brief VSM上のアドレスを表示する。
		//! @param[in] name アドレスに併記する変数名
		//! @note DispVarStack() のアドレスと照合して、コピーや再代入後の参照先を確認できる。
		void DispAddress(const char* name = "") const {
			printf("[%p] %s\n", (void*)GetVar(), name);
		}
};

// グローバル版関数の定義 (ADL問題を承知で便利さ優先)
namespace ArcsNeuron {
	//! @brief エッジ変数にReLUを適用する。
	template<typename T>
	//! @tparam T 値と勾配の型
	//! @param[in] input 活性化前の変数
	//! @return 入力と同じテープに記録したReLUの出力変数
	ArcsNeu<T> ReLU(const ArcsNeu<T>& input){
		return ArcsNeu<T>::ReLU(input);
	}
}
}
#endif
