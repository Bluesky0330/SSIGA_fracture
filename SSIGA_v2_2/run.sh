#!/bin/bash
set -euo pipefail

# --- 色・装飾定義 ---
CYAN='\033[36m'
YELLOW='\033[33m'
GREEN='\033[32m'
RED='\033[1;31m'
RESET='\033[0m'

# ローカル端末(Cygwin)側もUTF-8で扱う
export LANG=ja_JP.UTF-8
export LC_ALL=ja_JP.UTF-8

# プレフィックス定義
P_LOC="${CYAN}[Local]${RESET} "
P_REM="${CYAN}[Remote]${RESET}"

# --- ヘッダー関数 ---
print_section() {
    echo -e "\n${CYAN}============================================================${RESET}"
    echo -e "${CYAN}   $1${RESET}"
    echo -e "${CYAN}============================================================${RESET}"
}
print_sub() {
    echo -e "${YELLOW}--- $1 ---${RESET}"
}

# --- 設定 ---
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
DIR_NAME=$(basename "$SCRIPT_DIR")
REMOTE_DIR="~/$DIR_NAME"
REMOTE_LOG="$REMOTE_DIR/remote_log.txt"
REMOTE_LOG_COLOR="$REMOTE_DIR/remote_log_color.txt"
REMOTE_ENV="LANG=ja_JP.UTF-8 LC_ALL=ja_JP.UTF-8"

# --- 引数処理 ---
FORCE_RUN=false
INPUT_OVERRIDE=""
ARGS=()
MAKE_EXTRA_ARGS=""
ABORTED=false

while [[ $# -gt 0 ]]; do
    case $1 in
        -f|--force)
            FORCE_RUN=true
            shift
            ;;
        -i|--input)
            [ $# -ge 2 ] || { echo "-i には値が必要です"; exit 1; }
            INPUT_OVERRIDE="$2"
            shift 2
            ;;
        *)
            ARGS+=("$1")
            shift
            ;;
    esac
done

if [ "$FORCE_RUN" = "true" ]; then
    MAKE_EXTRA_ARGS="KEEP_DISPLACEMENT=1"
fi

# カンマ区切りなら、ケースごとに自分自身を呼び出す
if [[ "$INPUT_OVERRIDE" == *,* ]]; then
    IFS=',' read -ra CASES <<< "$INPUT_OVERRIDE"
    PASS=(${ARGS[@]+"${ARGS[@]}"})
    if [ "$FORCE_RUN" = "true" ]; then PASS+=(-f); fi
    for c in "${CASES[@]}"; do
        print_section "CASE: $c"
        "$0" ${PASS[@]+"${PASS[@]}"} -i "$c" || exit $?
    done
    exit 0
fi

# 引数を再割り当て
set -- ${ARGS[@]+"${ARGS[@]}"}
HOST="${REMOTE_HOST:-}"
TARGET=""
OUTPUT_SUBDIR=""

if [ $# -eq 2 ]; then
    HOST="$1"
    TARGET="$2"
elif [ $# -eq 1 ]; then
    TARGET="$1"
fi

# INPUT_NAME の決定: -i 指定を優先、なければ Makefile の「最後の」有効行
# (Makefile は後の代入が前を上書きするため、awk も最後の行を採用する)
INPUT_NAME=""
if [ -n "$INPUT_OVERRIDE" ]; then
    INPUT_NAME="$INPUT_OVERRIDE"
    MAKE_EXTRA_ARGS="${MAKE_EXTRA_ARGS:+$MAKE_EXTRA_ARGS }INPUT_NAME=$INPUT_NAME"
elif [ -f "$SCRIPT_DIR/Makefile" ]; then
    INPUT_NAME=$(awk -F':=' '/^[[:space:]]*INPUT_NAME[[:space:]]*:=/ {gsub(/^[[:space:]]+|[[:space:]]+$/, "", $2); name=$2} END{print name}' "$SCRIPT_DIR/Makefile")
fi

if [ -n "$INPUT_NAME" ]; then
    OUTPUT_SUBDIR="output_$INPUT_NAME"
elif [ -n "$TARGET" ]; then
    OUTPUT_SUBDIR="output_$TARGET"
fi

[ -z "$HOST" ] && { echo "Usage: $0 [user@host] <make_target> [-f|--force] [-i case1,case2,...]"; exit 1; }

# tmuxセッション名にはピリオド(.)が使えないため、_に置換
SAFE_TARGET="${TARGET//./_}"
SAFE_INPUT="${INPUT_NAME//./_}"
SESSION="build_${DIR_NAME}_${SAFE_TARGET}${SAFE_INPUT:+_$SAFE_INPUT}"

# --- 1. リモートの状態確認 ---
print_section "状態確認"

# make 実行中の PID を取得。
# 実際に起動される "make <MAKE_EXTRA_ARGS> <TARGET>" と同じ文字列で照合する。
# (INPUT_NAME=SCCHP_v1 と SCCHP_v10 の部分一致も、引数列の連続一致で防げる)
MATCH="make ${MAKE_EXTRA_ARGS:+$MAKE_EXTRA_ARGS }$TARGET"
CHECK_CMD="ps -eo pid,comm,args --no-headers | awk -v m=\"$MATCH\" '\$2 == \"make\" && index(\$0, m) > 0 {print \$1; exit}'"
REMOTE_PID=$(ssh "$HOST" "$REMOTE_ENV $CHECK_CMD")

MODE=""
if [ -n "$REMOTE_PID" ]; then
    # A. 実行中 -> 強制フラグがあっても、実行中はアタッチを優先（安全のため）
    MODE="ATTACH"
    echo -e "${P_REM} 実行中のプロセスを検知 (PID: $REMOTE_PID)"
    if [ "$FORCE_RUN" = "true" ]; then
        echo -e "${YELLOW}※ -f が指定されましたが、実行中のためアタッチします。再実行したい場合はリモートで停止してください。${RESET}"
    fi
else
    # B. 停止中
    if [ "$FORCE_RUN" = "true" ]; then
        MODE="RERUN"
        echo -e "${P_LOC} ${RED}強制再実行モード (-f)${RESET}"
    elif ! ssh "$HOST" "test -d $REMOTE_DIR/analysis/$OUTPUT_SUBDIR"; then
        # リモートに出力ディレクトリが無い = 未実行のケース
        # (2ケース目以降が「変更なし -> SYNC」と判定されて解析が走らないのを防ぐ)
        MODE="RERUN"
        echo -e "${P_LOC} 未実行のケース ($OUTPUT_SUBDIR) -> 実行"
    else
        # 通常フロー: 未回収ファイルの確認
        UNSYNCED_COUNT=$(rsync -nai "$HOST:$REMOTE_DIR/analysis/$OUTPUT_SUBDIR/" "$SCRIPT_DIR/analysis/$OUTPUT_SUBDIR/" 2>/dev/null | grep '^>f' | wc -l || true)

        if [ "$UNSYNCED_COUNT" -gt 0 ]; then
            print_sub "未回収データの検出"
            echo -e "${YELLOW}解析は既に終了していますが、未回収の結果 ($UNSYNCED_COUNT files) があります。${RESET}"
            echo -e "${P_LOC} 上書き防止のため、結果を回収して終了します。"
            echo -e "${P_LOC} (再解析したい場合は回収後に再度実行するか、-f オプションを付けてください)"

            echo -e "${P_LOC} ダウンロード中..."
            mkdir -p "$SCRIPT_DIR/analysis/$OUTPUT_SUBDIR"
            rsync -azP "$HOST:$REMOTE_DIR/analysis/$OUTPUT_SUBDIR/" "$SCRIPT_DIR/analysis/$OUTPUT_SUBDIR/" 2>/dev/null || true
            rsync -azP "$HOST:$REMOTE_DIR/remote_log.txt" "$SCRIPT_DIR/analysis/$OUTPUT_SUBDIR/" 2>/dev/null || true

            echo -e "${GREEN}===== 回収完了 =====${RESET}"
            exit 0
        else
            # 未回収なし -> ソース変更チェック
            CHANGE_COUNT=$(rsync -nai --exclude='*output*' --exclude='.git' "$SCRIPT_DIR/" "$HOST:$REMOTE_DIR/" | grep '^<' | wc -l || true)

            if [ "$CHANGE_COUNT" -gt 0 ]; then
                MODE="RERUN"
                echo -e "${P_LOC} ソース変更あり ($CHANGE_COUNT files) -> 再実行"
            else
                MODE="SYNC"
                echo -e "${P_LOC} 変更なし -> 結果回収のみ"
            fi
        fi
    fi
fi

# --- 2. 分岐実行 (ATTACH / RERUN) ---

if [ -n "$TARGET" ] && [ "$MODE" != "RERUN" ]; then
    echo -e "${P_REM} makeターゲットの存在チェック (SYNC/ATTACH): $TARGET"
    if ! ssh "$HOST" "$REMOTE_ENV cd $REMOTE_DIR && make -n $MAKE_EXTRA_ARGS $TARGET >/dev/null 2>&1"; then
        echo -e "${RED}${P_REM} Error: make ターゲット '$TARGET' がリモートに存在しないか make 実行時にエラーが発生しました。中止します。${RESET}"
        ssh "$HOST" "cat $REMOTE_LOG" || true
        exit 1
    fi
fi

if [ "$MODE" = "RERUN" ]; then
    print_section "解析再実行 (RERUN)"

    print_sub "ファイル同期"
    echo -e "${P_LOC} rsync実行中..."
    rsync -azP --exclude='*output*' "$SCRIPT_DIR/" "$HOST:$REMOTE_DIR/"

    print_sub "リモート実行準備"
    echo -e "${P_REM} ログ初期化 & 古いセッションの削除"
    # 重要: 古いセッション(PIDなし)が残っているとnew-sessionが失敗するため、確実にkill
    ssh "$HOST" "$REMOTE_ENV mkdir -p $REMOTE_DIR && rm -f $REMOTE_LOG $REMOTE_LOG_COLOR && printf '\xEF\xBB\xBF' > $REMOTE_LOG && : > $REMOTE_LOG_COLOR && tmux kill-session -t $SESSION 2>/dev/null || true"

    echo -e "${P_REM} makeターゲットの存在チェック: $TARGET"
    if ! ssh "$HOST" "$REMOTE_ENV cd $REMOTE_DIR && make -n $MAKE_EXTRA_ARGS $TARGET >/dev/null 2>&1"; then
        echo -e "${RED}${P_REM} Error: make ターゲット '$TARGET' が見つからないか make 実行時にエラーが発生しました。中止します。${RESET}"
        ssh "$HOST" "cat $REMOTE_LOG" || true
        exit 1
    fi

    # Makeコマンド — bash -lc で実行し、端末はカラーのまま、ログはANSIシーケンス除去して保存
    MAKE_CMD="bash -lc 'cd $REMOTE_DIR && $REMOTE_ENV TERM=xterm-256color CLICOLOR_FORCE=1 FORCE_COLOR=1 stdbuf -oL -eL make $MAKE_EXTRA_ARGS $TARGET 2>&1 | tee -a $REMOTE_LOG_COLOR >(stdbuf -oL sed -r '\''s/\x1B\[[0-9;]*[A-Za-z]//g'\'' >> $REMOTE_LOG)'"

    echo -e "${P_REM} tmuxセッション作成 & make投入"
    ssh "$HOST" "$REMOTE_ENV tmux new-session -d -s $SESSION 2>/dev/null || true"
    ssh "$HOST" "tmux send-keys -t $SESSION \"$MAKE_CMD\" C-m"

    # 起動待機
    for i in {1..5}; do
        sleep 1
        REMOTE_PID=$(ssh "$HOST" "$REMOTE_ENV $CHECK_CMD")
        [ -n "$REMOTE_PID" ] && break
    done

    if [ -n "$REMOTE_PID" ]; then
        echo -e "${GREEN}${P_REM} 解析開始 (PID: $REMOTE_PID)${RESET}"
    else
        echo -e "${YELLOW}${P_REM} 解析は起動直後に完了したか、PID の検出がタイムアウトしました。ログと出力を回収します。${RESET}"
        ssh "$HOST" "cat $REMOTE_LOG" || true
    fi
fi

# --- 3. ログ監視 (ATTACH or RERUN) ---
if [ "$MODE" != "SYNC" ] && [ -n "$REMOTE_PID" ]; then
    print_section "ログモニタリング"
    echo -e "  - ${RED}'q' キー${RESET} : デタッチ (複数ケース実行時はループ全体も終了)"
    echo -e "  - ${RED}'x' キー${RESET} : Ctrl+C (SIGINT) 相当 — リモート解析を中断 (ループ全体も終了)"
    echo ""

    ssh "$HOST" "$REMOTE_ENV stdbuf -oL tail -n +1 -f $REMOTE_LOG_COLOR --pid=$REMOTE_PID" < /dev/null &
    SSH_PID=$!
    trap 'kill $SSH_PID 2>/dev/null || true' EXIT

    key=""
    while kill -0 $SSH_PID 2>/dev/null; do
        key=""
        read -t 0.5 -n 1 key || true
        if [[ $key == "q" ]]; then
            echo -e "\n${YELLOW}=== デタッチしました ===${RESET}"
            exit 130
        fi

        if [[ $key == "x" || $key == "X" ]]; then
            echo -e "\n${YELLOW}=== SIGINT をリモートプロセスに送信します (Ctrl+C 相当) ===${RESET}"
            # tmux セッション内のプロセスに Ctrl-C を送信
            ssh "$HOST" "$REMOTE_ENV tmux send-keys -t $SESSION C-c" >/dev/null 2>&1 || true
            echo -e "${YELLOW}リモートプロセスに SIGINT を送信しました。${RESET}"
            # ローカルの tail プロセスを終了して、ログ監視ループを抜ける
            kill $SSH_PID 2>/dev/null || true
            ABORTED=true
            break
        fi
    done
fi

# --- 4. 結果回収 ---
print_section "結果回収"
print_sub "Remote -> Local 同期"

mkdir -p "$SCRIPT_DIR/analysis/$OUTPUT_SUBDIR"

echo -e "${P_LOC} rsync実行中..."
rsync -azP "$HOST:$REMOTE_DIR/analysis/$OUTPUT_SUBDIR/" "$SCRIPT_DIR/analysis/$OUTPUT_SUBDIR/" 2>/dev/null || true
rsync -azP "$HOST:$REMOTE_DIR/remote_log.txt" "$SCRIPT_DIR/analysis/$OUTPUT_SUBDIR/" 2>/dev/null || true
rsync -azP "$HOST:$REMOTE_DIR/remote_log_color.txt" "$SCRIPT_DIR/analysis/$OUTPUT_SUBDIR/" 2>/dev/null || true

if [ "$ABORTED" = "true" ]; then
    echo -e "\n${YELLOW}===== 中断されました (結果は回収済み) =====${RESET}"
    exit 130
fi

echo -e "\n${GREEN}===== 全工程完了 =====${RESET}"