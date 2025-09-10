#!/bin/bash
script_dir=$(cd "$(dirname "$0")"; pwd)
source_dir=$script_dir/../../
build_dir=$script_dir/deploy

build_type=$1
if [ -z "$build_type" ]; then
    build_type="Release"
fi

rm -rf $build_dir

bash $script_dir/setup.sh $build_type

export QT_LIB_PATH=/Users/jasonchen/tools/qt/6.5.3/macos

cmake \
    -DQT5=on \
    -DCMAKE_BUILD_TYPE:STRING=$build_type  \
    -DCMAKE_EXPORT_COMPILE_COMMANDS:BOOL=TRUE  \
    --no-warn-unused-cli \
    -S$source_dir \
    -B$build_dir

cmake  --build $build_dir  --config $build_dir  -j20 