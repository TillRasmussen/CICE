#!/usr/bin/env -S csh -f

# Compare CICE history files
#-----------------------------------------------------------
#
# usage: comparehist.csh base_file test_file
#     compares two history files
# usage: comparehist.csh base_dir test_dir
#     compares every history file present in both directories
# usage: comparehist.csh run_dir base_testid test_testid
#     compares every case run under both testids, for a whole suite
#
# Only problems are reported, and the last line always gives the
# denominator: "all OK (N files compared)", or "M of N files differ".  N
# matters either way, because a small N means the comparison found almost
# nothing to compare, which reads like success.
#
# Return Codes
#  0 = pass
#  1 = fail
#  2 = missing data
#  3 = netcdf history found but no ncdump to read it
#  9 = usage error
#
# Unlike comparerest.csh this cannot always use cmp directly: netcdf
# history files record the wall clock in the :history and :date_created
# global attributes, so two identical runs never produce identical
# bytes.  Those two lines are dropped and the rest of the dump compared,
# which covers the data as well as the metadata.  Binary history carries
# no stamp and is compared directly; only its .hdr has one.
#
# Classic netcdf is compared byte for byte, ignoring only the stamp
# window.  netcdf4 files are HDF5 underneath and their byte layout need
# not repeat for identical data, so those go through ncdump.

if ( $#argv != 2 && $#argv != 3 ) then
  echo "Error in ${0}"
  echo "Usage: ${0} <base_file> <test_file>"
  echo "   compares two history files"
  echo "Usage: ${0} <base_dir> <test_dir>"
  echo "   compares every history file present in both directories"
  echo "Usage: ${0} <run_dir> <base_testid> <test_testid>"
  echo "   compares every case run under both testids"
  exit 9
endif

# --- locate the readers -----------------------------------------------
# ncdump ships with netcdf, so it exists wherever netcdf history can be
# written, but it is not always on PATH.  nc-config knows the prefix.
# The lookup is delegated to sh, which has command -v; csh does not.
#
# h5diff is required too.  netcdf4 history is HDF5 underneath and has to
# be compared by content rather than by bytes; h5diff does that natively,
# where ncdump has to render the whole file as text first.  ncdump alone
# is correct but an order of magnitude slower, and a suite that quietly
# took that path would look like it passed in its own good time.

set ncdump = `sh -c 'command -v ncdump 2>/dev/null'`
if ( "${ncdump}" == "" ) then
  set ncprefix = `sh -c 'command -v nc-config >/dev/null 2>&1 && nc-config --prefix 2>/dev/null'`
  if ( "${ncprefix}" != "" ) then
    if ( -x ${ncprefix}/bin/ncdump ) set ncdump = ${ncprefix}/bin/ncdump
  endif
endif

set h5diff = `sh -c 'command -v h5diff 2>/dev/null'`
if ( "${h5diff}" == "" ) then
  set h5prefix = `sh -c 'command -v h5cc >/dev/null 2>&1 && h5cc -showconfig 2>/dev/null | grep -i "Installation point" | cut -d: -f2'`
  if ( "${h5prefix}" != "" ) then
    if ( -x ${h5prefix}/bin/h5diff ) set h5diff = ${h5prefix}/bin/h5diff
  endif
endif

# h5diff is only useful here if it can be told to ignore the two
# timestamp attributes, which every pair of runs differs in.  That is
# --exclude-attribute, added in hdf5 1.12.  Probe once rather than per
# file, and fall back to ncdump when it is not available.
set h5excl = ""
if ( "${h5diff}" != "" ) then
  set h5has = `${h5diff} --help |& grep -c exclude-attribute`
  if ( ${h5has} > 0 ) then
    set h5excl = "--exclude-attribute /"
  else
    set h5diff = ""
  endif
endif

# --- build the list of pairs to compare -------------------------------
# base_* are the baseline copies the test harness stages into the run
# directory; comparing those against each other says nothing.

set base_files = ()
set test_files = ()

set nonomatch

if ( $#argv == 3 ) then

  foreach base_case ( $argv[1]/*.$argv[2] )
    if ( ! -d ${base_case} ) continue
    set case_name = `basename ${base_case} .$argv[2]`
    set test_case = $argv[1]/${case_name}.$argv[3]
    if ( ! -d ${test_case} ) then
      echo "no counterpart under $argv[3]: ${case_name}"
      continue
    endif
    foreach test_data ( ${test_case}/history/iceh* )
      if ( ! -e ${test_data} ) continue
      set test_file = ${test_data:t}
      set isbase = `echo ${test_file} | grep -c '^base_'`
      if ( ${isbase} != 0 ) continue
      set base_files = ( ${base_files} ${base_case}/history/${test_file} )
      set test_files = ( ${test_files} ${test_data} )
    end
  end

else if ( -f $argv[1] ) then

  set base_files = ( $argv[1] )
  set test_files = ( $argv[2] )

else

  foreach test_data ( $argv[2]/iceh* )
    if ( ! -e ${test_data} ) continue
    set test_file = ${test_data:t}
    set isbase = `echo ${test_file} | grep -c '^base_'`
    if ( ${isbase} != 0 ) continue
    set base_files = ( ${base_files} $argv[1]/${test_file} )
    set test_files = ( ${test_files} ${test_data} )
  end

endif

unset nonomatch

if ( $#test_files == 0 ) then
  echo "no history files found"
  exit 2
endif

# Which tools are needed depends on what was found, not on what the machine
# has.  Binary history is compared with cmp and needs neither, so a binary
# run must not be stopped by a missing netcdf tool.  Decide here, once the
# file list is known but before any comparison, so a suite still aborts up
# front rather than part way through.

set need_nc = 0
set need_h5 = 0
set i = 1
while ( $i <= $#test_files )
  set scanf = $test_files[$i]
  if ( "${scanf:e}" == "nc" ) then
    set need_nc = 1
    set magic = `head -c4 ${scanf} | od -An -tx1 | tr -d ' '`
    if ( "${magic}" == "89484446" ) set need_h5 = 1
  endif
  @ i = $i + 1
end

if ( ${need_nc} == 1 && "${ncdump}" == "" ) then
  echo "${0}: ERROR ncdump not found, and netcdf history was found."
  echo "  It is needed for netcdf4/hdf5 history and for any classic file"
  echo "  without a creation stamp.  Load the netcdf module, or put"
  echo "  nc-config on PATH so the prefix can be found."
  exit 4
endif

if ( ${need_h5} == 1 && "${h5diff}" == "" ) then
  echo "${0}: ERROR h5diff with --exclude-attribute not found, and hdf5"
  echo "  history was found.  Those files carry two timestamp attributes"
  echo "  that differ between any two runs, so the comparison needs"
  echo "  --exclude-attribute, added in hdf5 1.12.  Load a newer hdf5"
  echo "  module, or put h5cc on PATH so the prefix can be found."
  exit 4
endif

# --- compare ----------------------------------------------------------

set failure = 0
set ndiff   = 0

set n = 1
while ( $n <= $#test_files )
  set base_data = $base_files[$n]
  set test_data = $test_files[$n]
  set skip = 0

  if ( ! -e ${base_data} || ! -e ${test_data} ) then
    if (${failure} == 0) set failure = 2
    echo "MISSING  ${base_data}"

    else if ( "${test_data:e}" == "nc" ) then
      # ⚠ The window trick only holds for CLASSIC netcdf.  A netcdf4 file
      # is HDF5 underneath (magic \x89HDF), and HDF5 writes object headers,
      # B-trees and chunk indices whose layout need not repeat between two
      # writes of identical data, so no fixed ignore-window can work.  Send
      # those to ncdump instead: slower, but it compares what the file
      # MEANS rather than how it is laid out.  io_suite's iohdf5 rows are
      # the ones that need this.
      set magic = `head -c4 ${base_data} | od -An -tx1 | tr -d ' '`
      if ( "${magic}" == "89484446" ) then
        # h5diff returns 0 same, 1 different, 2 trouble.  Trust it only
        # for the first two; anything else means it could not do the job
        # and ncdump decides instead.
        set h5rc = 2
        if ( "${h5diff}" != "" ) then
          ${h5diff} -q ${h5excl} ${base_data} ${test_data} >& /dev/null
          set h5rc = ${status}
        endif
        if ( ${h5rc} == 1 ) then
          set failure = 1
          @ ndiff = ${ndiff} + 1
          echo "FAIL  ${test_data}"
        else if ( ${h5rc} != 0 ) then
          set ckb = `${ncdump} ${base_data} | grep -v ':history =' | grep -v ':date_created =' | cksum`
          set ckt = `${ncdump} ${test_data} | grep -v ':history =' | grep -v ':date_created =' | cksum`
          if ( "${ckb}" != "${ckt}" ) then
            set failure = 1
            @ ndiff = ${ndiff} + 1
            echo "FAIL  ${test_data}"
          endif
        endif
      else
        # Two identical runs differ only in the :history and :date_created
        # attributes, which sit together near the start of the header --
        # measured at bytes 716 to about 815 of a CICE history file.  So
        # compare the raw bytes and ask whether anything outside that
        # window differs.  cmp reads the file once in binary, where ncdump
        # would render it as text: over a gigabyte for a gx1 row.
        set sb = `wc -c < ${base_data}`
        set st = `wc -c < ${test_data}`
        if ( ${sb} != ${st} ) then
          set failure = 1
          @ ndiff = ${ndiff} + 1
          echo "FAIL  ${test_data}"
        else
          set anchor = `grep -abo 'This dataset was created on' ${base_data} | head -1 | cut -d: -f1`
          if ( "${anchor}" == "" ) then
            # no stamp to allow for; fall back to the slow comparison
            set ckb = `${ncdump} ${base_data} | grep -v ':history =' | grep -v ':date_created =' | cksum`
            set ckt = `${ncdump} ${test_data} | grep -v ':history =' | grep -v ':date_created =' | cksum`
            if ( "${ckb}" != "${ckt}" ) then
              set failure = 1
              @ ndiff = ${ndiff} + 1
              echo "FAIL  ${test_data}"
            endif
          else
            # the window must cover the two stamps and nothing else.  The
            # attribute after them is io_flavor, so end just before it;
            # fall back to a fixed span if it is absent.  Measured on a
            # CICE history file: stamps at 716-813, io_flavor at 820.
            # grep -abo gives 0-based offsets, cmp counts from 1, so the stamp
            # starts at anchor+1 and the byte before io_flavor is ioflav.
            # Measured: anchor 704, io_flavor 808, the two stamps filling the
            # 104 bytes between, so a fallback of 100 was too short.
            set ioflav = `grep -abo 'io_flavor' ${base_data} | head -1 | cut -d: -f1`
            @ lo = ${anchor} + 1
            if ( "${ioflav}" == "" ) then
              @ hi = ${anchor} + 160
            else
              @ hi = ${ioflav}
            endif
            # Compare the two regions outside the window directly.  awk is
            # avoided on purpose: csh substitutes $1 inside single quotes and
            # does not honour a backslash there, so the program cannot be
            # quoted portably.  cmp -n limits the length, cmp -i skips ahead.
            @ head = ${lo} - 1
            set outside = 0
            if ( ${head} > 0 ) then
              cmp -s -n ${head} ${base_data} ${test_data}
              if ( ${status} != 0 ) set outside = 1
            endif
            cmp -s -i ${hi} ${base_data} ${test_data}
            if ( ${status} != 0 ) set outside = 1
            if ( ${outside} != 0 ) then
              set failure = 1
              @ ndiff = ${ndiff} + 1
              echo "FAIL  ${test_data}"
            endif
          endif
        endif

      endif
  else if ( "${test_data:e}" == "hdr" ) then
    set ckb = `grep -v 'created on' ${base_data} | cksum`
    set ckt = `grep -v 'created on' ${test_data} | cksum`
    if ( "${ckb}" != "${ckt}" ) then
      set failure = 1
      @ ndiff = ${ndiff} + 1
      echo "FAIL  ${test_data}"
    endif

  else
    cmp -s ${base_data} ${test_data}
    if ( ${status} != 0 ) then
      set failure = 1
      @ ndiff = ${ndiff} + 1
      echo "FAIL  ${test_data}"
    endif

  endif

  @ n = $n + 1
end

if ( ${failure} == 0 ) then
  echo "all OK ($#test_files files compared)"
else
  echo "${ndiff} of $#test_files files differ"
endif

exit ${failure}
