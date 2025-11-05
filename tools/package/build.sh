#!/bin/bash
script_dir=$(cd "$(dirname "$0")"; pwd)
source_dir=$script_dir/../../
# build_dir=$script_dir/deploy

build_type=$1
if [ -z "$build_type" ]; then
    build_type="Release"
fi

build_dir=$2
if [ -z "$build_dir" ]; then
    build_dir=$script_dir/deploy
fi

rm -rf $build_dir

bash $script_dir/setup.sh $build_type

cmake \
    -DCMAKE_BUILD_TYPE:STRING=$build_type  \
    -DCMAKE_EXPORT_COMPILE_COMMANDS:BOOL=TRUE  \
    --no-warn-unused-cli \
    -S$source_dir \
    -B$build_dir

cmake  --build $build_dir  --config $build_dir  -j20 

cmake  --install $build_dir   --strip --config $build_type