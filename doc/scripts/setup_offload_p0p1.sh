#!/bin/bash
# setup_offload_p0p1.sh — dlb_offload.md P0/P1 实验臂创建（在远端登录节点执行）
# 臂：off0base1-3（无 offload 基线，键缺席）
#     off0probe1-3（offloadProbe true，P0 时间戳）
#     off1obs1-3（offloadProbe+offloadObserve true，P1 observe-only）
#     off0smoke（40 步 probe+observe，插桩冒烟）
# 不覆盖任何既有目录（存在即跳过）。
set -e
B=/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new/case/ltz-paper/ocm-moss3d/500wcell
SRC=$B/m24o8

add_keys () {  # $1=dir $2=keys
    # m24o8 的 controlDict 顶层 dict 无闭合 '}'（OF 容忍 EOF），且最后一个
    # 行首 '}' 是 functions 子字典的闭括号——绝不能插在那里（会被当作
    # functionObject 导致启动 fatal）。键一律追加到文件末尾。
    printf "\n// dlb_offload.md\n%s\n" "$2" >> "$1/system/controlDict"
}

mk_arm () {  # $1=name $2=endTime(可选) $3=keys(可选)
    local arm=$1
    if [ -d "$B/m24o8/$arm" ]; then echo "SKIP existing $arm"; return; fi
    mkdir -p "$B/m24o8/$arm"
    cp -al "$SRC/constant" "$B/m24o8/$arm/constant"
    cp -al "$SRC/boundaries" "$B/m24o8/$arm/boundaries"
    cp -r "$SRC/system" "$B/m24o8/$arm/system"
    sed 's/--job-name=orion105km-500w/--job-name='"$arm"'/' \
        "$SRC/run-hpc.slurm" > "$B/m24o8/$arm/run-hpc.slurm"
    if [ -n "$2" ]; then
        sed -i 's/^endTime .*/endTime '"$2"';/' "$B/m24o8/$arm/system/controlDict"
    fi
    if [ -n "$3" ]; then
        add_keys "$B/m24o8/$arm" "$3"
    fi
    echo "CREATED $arm"
}

mk_arm off0smoke 2e-4 "offloadProbe true; offloadObserve true;"
mk_arm off0base1
mk_arm off0base2
mk_arm off0base3
mk_arm off0probe1 "" "offloadProbe true;"
mk_arm off0probe2 "" "offloadProbe true;"
mk_arm off0probe3 "" "offloadProbe true;"
mk_arm off1obs1 "" "offloadProbe true; offloadObserve true;"
mk_arm off1obs2 "" "offloadProbe true; offloadObserve true;"
mk_arm off1obs3 "" "offloadProbe true; offloadObserve true;"
echo ALL_DONE
