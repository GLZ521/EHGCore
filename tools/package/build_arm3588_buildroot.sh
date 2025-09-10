#!/bin/bash
script_dir=$(cd "$(dirname "$0")"; pwd)
source_dir=$script_dir/../../

build_type=$1
if [ -z "$build_type" ]; then
    build_type="Release"
fi

build_dir=$2
if [ -z "$build_dir" ]; then
    build_dir=$script_dir/deploy_3588
fi

rm -rf $build_dir

bash $script_dir/setup_3588_profile.sh $build_type
cmake \
    -DCMAKE_TOOLCHAIN_FILE=.conan/Release/conan_toolchain.cmake \
    -DCMAKE_BUILD_TYPE:STRING=$build_type \
    -DCMAKE_EXPORT_COMPILE_COMMANDS:BOOL=TRUE \
    --no-warn-unused-cli \
    -S$source_dir -B$build_dir

cmake  --build $build_dir  --config $build_dir  -j20 

cmake  --install $build_dir   --strip --config $build_type

echo bindir "$build_dir/$build_type"
cp $script_dir/start.sh $build_dir/install/$build_type

echo $build_dir/install/$build_type