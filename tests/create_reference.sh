#!/bin/bash
#
# Reference result creator using built fistr1
#

echo_err () {
  ESC=$(printf '\033')
  echo "${ESC}[31m$1${ESC}[m" >&2
}

check_executable () {
  if [[ ! -x $1 ]]; then
    echo_err "$1 is not executable"
    exit 1
  fi
}

usage () {
  cat <<EOM
Usage: $(basename "$0") [OPTION]...
  -h          Display this help
  -f VALUE    fistr1 binary path       (Default: ../build/fistr1/fistr1)
EOM
}

fistr1=`pwd`/../build/fistr1/fistr1
errors=0
while getopts ":d:p:t:f:e:r:h" optKey; do
  case "$optKey" in
    f)
      fistr1=${OPTARG};;
    h)
      usage; exit 0;;
    *)
      usage; exit 1;;
  esac
done

check_executable $fistr1

write_hecmw_ctrl () {
  ctrl_cnt=$1
  ctrl_res=$2
cat <<EOL > hecmw_ctrl.dat
!MESH, NAME=fstrMSH,TYPE=$MESHTYPE
${mesh}
!CONTROL,NAME=fstrCNT
${ctrl_cnt}
!RESULT,NAME=fstrRES,IO=OUT
${ctrl_res}
!RESULT,NAME=vis_out,IO=OUT
${mesh}

EOL
  if [ -e $cnt_eig ]; then
cat <<EOL >> hecmw_ctrl.dat
!RESULT,NAME=fstrDYNA,IO=OUT
${dres}
!RESULT,NAME=result-in,IO=IN
${eres}
EOL
  fi
  if [ -e $cnt_heat ]; then
cat <<EOL >> hecmw_ctrl.dat
!RESULT,NAME=fstrTEMP,IO=IN
${hres}
EOL
  fi
}

for path in $(find . -not -path "./_archive/*" -type f \( -name "*.msh" -o -name "*.inp" \) ); do
  dir=$(dirname $path)
  mesh=$(basename $path)
  cnt=${mesh%.*}.cnt
  cnt_eig=${mesh%.*}_eigen.cnt
  cnt_heat=${mesh%.*}_heat.cnt
  res=${mesh%.*}.res
  eres=${mesh%.*}_eigen.res
  dres=${mesh%.*}_dyna.res
  hres=${mesh%.*}_heat.res
  [ "${mesh##*.}" = "inp" ] && MESHTYPE=INP || MESHTYPE=HECMW-ENTIRE

  # A problem with expected.txt (numerical) is decided by it alone and has no reference results.
  # Neither has a case that must stop (.exit)
  if [ -e $dir/expected.txt ] || [ -e $dir/${mesh%.*}.exit ]; then
    continue
  fi
  if ls $dir/${res}.* > /dev/null 2>&1; then
    echo_err ${res}" exists. Skip this mesh file."
    continue
  fi
  # Remove previous results if exists
  rm -fr $dir/${mesh}_psf*
  rm -fr $dir/${res}*
  rm -fr $dir/${dres}*

  # an inp file without a cnt file of the same name has the analysis data in itself
  if [ ! -e $dir/$cnt ] && [ "${mesh##*.}" = "inp" ]; then
    cnt=$mesh
  fi
  if [ ! -e $dir/$cnt ]; then
    echo_err "*.cnt file for $path is not found. Skip this mesh file."
    continue
  fi

  pushd $dir
  #
  # Frequency response analysis reads the modes of a preceding eigen analysis,
  # so run it first and hand over its log file and result files
  #
  if [ -e $cnt_eig ]; then
    write_hecmw_ctrl $cnt_eig $eres
    $fistr1 -t 1
    mv 0.log eigen_0.log
  fi
  #
  # A thermal stress analysis reading temperatures by READRESULT reads the result
  # of a preceding heat analysis, so run it first
  #
  if [ -e $cnt_heat ]; then
    write_hecmw_ctrl $cnt_heat $hres
    $fistr1 -t 1
  fi
  write_hecmw_ctrl $cnt $res
  $fistr1 -t 1
  rm -f hecmw_ctrl.dat FSTR.msg 0.log eigen_0.log FSTR.sta FSTR.dbg.0 hecmw_vis.ini dyna*.txt
  rm -f ${eres}.* ${hres}.*
  popd
done
