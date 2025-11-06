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

conan_profile_path=$3

setup_script=setup_3588_profile.sh
generic_build_script=$script_dir/generic_build.sh
bash $generic_build_script $build_type $setup_script $build_dir $conan_profile_path