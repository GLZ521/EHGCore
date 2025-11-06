#!/bin/bash
script_dir=$(cd "$(dirname "$0")"; pwd)
source_dir=$script_dir/../..

build_type=$1
if [ -z "$build_type" ]; then
    build_type="Release"
fi

setup_script=$2
if [ -z "$setup_script" ]; then
    echo "setup script is empty"
    exit -1
fi

build_dir=$3
if [ -z "$build_dir" ]; then
    build_dir=$script_dir/deploy_3588
fi

rm -rf $build_dir

conan_profile_path=$4


bash $script_dir/${setup_script} $build_type $conan_profile_path
cmake \
    -DCMAKE_TOOLCHAIN_FILE=${source_dir}/.conan/$build_type/conan_toolchain.cmake \
    -DCMAKE_BUILD_TYPE:STRING=$build_type \
    -DCMAKE_EXPORT_COMPILE_COMMANDS:BOOL=TRUE \
    --no-warn-unused-cli \
    -S$source_dir -B$build_dir

cmake  --build $build_dir  --config $build_dir  -j20 

cmake  --install $build_dir   --strip --config $build_type

echo bindir "$build_dir/$build_type"
cp $script_dir/start.sh $build_dir/install/$build_type

echo $build_dir/install/$build_type