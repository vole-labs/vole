#Testing macro
macro (add_test_executable_with_lib _name)
	add_executable(test_${_name} "${_name}.cpp")
	target_link_libraries(test_${_name} ${EMP-OT_LIBRARIES})
endmacro()

# ---------------------------------------------------------------------------
# Self-contained CTest launchers. Each one starts every party itself on a
# dedicated port block and fails if ANY party exits non-zero. They need no
# external `./run` wrapper (which is not in the repo), so `ctest` runs them
# directly. The field is argv[3]: fp61 | fp107 | p128 | p192 | f2k | z2k.
# ---------------------------------------------------------------------------

# 2-party drivers (vole_fp, cvole_fp): party 1 = ALICE, party 2 = BOB.
macro (add_2party_field_test _name _field _port)
	add_test(NAME ${_name}_${_field}
		COMMAND sh -c "B='${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_${_name}'; \"$B\" 1 ${_port} ${_field} & p1=$!; \"$B\" 2 ${_port} ${_field}; r2=$?; wait $p1; r1=$?; exit $((r1 | r2))"
		WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")
endmacro()

# ncvole_fp: party 0 = server/committer, parties 1..2 = clients (n_client = 2).
macro (add_ncvole_field_test _field _port)
	add_test(NAME ncvole_fp_${_field}
		COMMAND sh -c "B='${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_ncvole_fp'; \"$B\" 0 ${_port} ${_field} & s=$!; \"$B\" 1 ${_port} ${_field} & a=$!; \"$B\" 2 ${_port} ${_field} & b=$!; wait $a; r1=$?; wait $b; r2=$?; wait $s; r0=$?; exit $((r0 | r1 | r2))"
		WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")
endmacro()

# mcvole_fp: n_party+1 processes, party ids 0..3 (king = party 3 = n_party).
macro (add_mcvole_field_test _field _port)
	add_test(NAME mcvole_fp_${_field}
		COMMAND sh -c "B='${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_mcvole_fp'; \"$B\" 0 ${_port} ${_field} & a=$!; \"$B\" 1 ${_port} ${_field} & b=$!; \"$B\" 2 ${_port} ${_field} & c=$!; \"$B\" 3 ${_port} ${_field} & d=$!; wait $a; r0=$?; wait $b; r1=$?; wait $c; r2=$?; wait $d; r3=$?; exit $((r0 | r1 | r2 | r3))"
		WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")
endmacro()

# mvole_fp: primal-LPN n-party VOLE, n_party+1 processes (king = party 3).
# _extra is passed as argv[4] ("cheat" makes verifier 1 misbehave).
macro (add_mvole_field_test _name _field _port _extra)
	add_test(NAME ${_name}
		COMMAND sh -c "B='${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_mvole_fp'; \"$B\" 0 ${_port} ${_field} ${_extra} & a=$!; \"$B\" 1 ${_port} ${_field} ${_extra} & b=$!; \"$B\" 2 ${_port} ${_field} ${_extra} & c=$!; \"$B\" 3 ${_port} ${_field} ${_extra} & d=$!; wait $a; r0=$?; wait $b; r1=$?; wait $c; r2=$?; wait $d; r3=$?; exit $((r0 | r1 | r2 | r3))"
		WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")
endmacro()

# Build the test executables (field chosen at run time via argv[3]).
add_test_executable_with_lib(vole_fp)
add_test_executable_with_lib(cvole_fp)
add_test_executable_with_lib(ncvole_fp)
add_test_executable_with_lib(mcvole_fp)
add_test_executable_with_lib(mvole_fp)
add_test_executable_with_lib(com_binding)
add_test_executable_with_lib(mpfss_chi)
add_test_executable_with_lib(vole_f2k)
add_test_executable_with_lib(vole_f2)
add_test_executable_with_lib(fp128_arith)
add_test_executable_with_lib(fp192_arith)
add_test_executable_with_lib(fp256_arith)
add_test_executable_with_lib(mpfss_check)
add_test_executable_with_lib(ggm_leaf)
add_test_executable_with_lib(cope)
add_test_executable_with_lib(lpn)
add_test_executable_with_lib(poly_hash)
add_test_executable_with_lib(ext_field)
add_test_executable_with_lib(base_svole)
add_test_executable_with_lib(vole_mixed)

# Local (no network) primal-LPN checks: parameter sets, per-root/stage/round
# matrices, GF(2^128) coefficients, MAC relation.
add_test(NAME lpn
	COMMAND "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_lpn"
	WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")

# Local (no network) MPFSS check arithmetic: Horner form and fixed-sequence
# power against the coefficient-array form.
add_test(NAME poly_hash
	COMMAND "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_poly_hash"
	WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")

# Local (no network) MPFSS check-coefficient test: per-tree chi, agreement.
add_test(NAME mpfss_chi
	COMMAND "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_mpfss_chi"
	WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")

# Local (no network) commitment checks: hiding sanity, shift-by-one, rank.
add_test(NAME com_binding
	COMMAND "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_com_binding"
	WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")

# Local (no network) p128 field arithmetic (2^128 - 159): known answers,
# reductions, identities, accumulators, FP128x2 lanes.
add_test(NAME fp128_arith
	COMMAND "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_fp128_arith"
	WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")

# Local (no network) p192 field arithmetic: known answers, reduction edges,
# identities, FP192x2 lanes.
add_test(NAME fp192_arith
	COMMAND "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_fp192_arith"
	WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")

# Local (no network) 256-bit field arithmetic (2^255-19, P-256): known
# answers, reductions incl. P-256's 384-bit sampling, identities, accumulators.
add_test(NAME fp256_arith
	COMMAND "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_fp256_arith"
	WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")

# Local (no network) SPFSS leaf conversion over every field, incl. p192's
# two-block leaves.
add_test(NAME ggm_leaf
	COMMAND "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_ggm_leaf"
	WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")

# Register every driver over the default field (fp61) and the Z_{2^k} ring (z2k,
# which exercises the MozZ2karella ring consistency checks). Distinct port blocks
# (>=64 apart; mcvole's mesh uses ~24 ports) so the cases can run under `ctest -j`.
add_2party_field_test(vole_fp  fp61 23110)
add_2party_field_test(vole_fp  z2k  23210)
add_test(NAME vole_f2
	COMMAND sh -c "B='${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_vole_f2'; \"$B\" 1 24010 & p1=$!; \"$B\" 2 24010; r2=$?; wait $p1; r1=$?; exit $((r1 | r2))"
	WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")
add_test(NAME vole_f2k
	COMMAND sh -c "B='${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_vole_f2k'; \"$B\" 1 23910 & p1=$!; \"$B\" 2 23910; r2=$?; wait $p1; r1=$?; exit $((r1 | r2))"
	WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")
add_2party_field_test(cvole_fp fp61 23310)
add_2party_field_test(cvole_fp z2k  23410)
add_ncvole_field_test(fp61 23510)
add_ncvole_field_test(z2k  23610)
add_mcvole_field_test(fp61 23710)
add_mcvole_field_test(z2k  23810)
add_mvole_field_test(mvole_fp_fp61  fp61 24110 "")
add_mvole_field_test(mvole_fp_f2k   f2k  24210 "")
# p128 (p = 2^128 - 159, limb-storage field): every driver.
add_2party_field_test(vole_fp  p128 26410)
add_2party_field_test(cvole_fp p128 26510)
add_ncvole_field_test(p128 26610)
add_mcvole_field_test(p128 26710)
add_mvole_field_test(mvole_fp_p128 p128 26810 "")
add_mvole_field_test(mvole_fp_cheat_p128 p128 26910 "cheat")
set_tests_properties(mvole_fp_cheat_p128 PROPERTIES WILL_FAIL TRUE TIMEOUT 600)
add_2party_field_test(cope p128 25050)

# p192 (p = 2^192 - 2^64 - 1, limb-storage field): every driver.
add_2party_field_test(vole_fp  p192 24410)
add_2party_field_test(cvole_fp p192 24510)
add_ncvole_field_test(p192 24610)
add_mcvole_field_test(p192 24710)
add_mvole_field_test(mvole_fp_p192 p192 24810 "")
add_2party_field_test(cope fp107 25010)
add_2party_field_test(cope p192  25020)
add_mvole_field_test(mvole_fp_cheat_p192 p192 24910 "cheat")
set_tests_properties(mvole_fp_cheat_p192 PROPERTIES WILL_FAIL TRUE TIMEOUT 600)

# 2^255-19 and NIST P-256 (four-limb fields; P-256 draws 384 bits per uniform
# element): every driver, COPE, and the inconsistent-verifier n-party case.
add_2party_field_test(vole_fp  p25519 25110)
add_2party_field_test(cvole_fp p25519 25210)
add_ncvole_field_test(p25519 25310)
add_mcvole_field_test(p25519 25410)
add_mvole_field_test(mvole_fp_p25519 p25519 25510 "")
add_mvole_field_test(mvole_fp_cheat_p25519 p25519 25610 "cheat")
set_tests_properties(mvole_fp_cheat_p25519 PROPERTIES WILL_FAIL TRUE TIMEOUT 600)
add_2party_field_test(cope p25519 25030)
add_2party_field_test(vole_fp  p256 25710)
add_2party_field_test(cvole_fp p256 25810)
add_ncvole_field_test(p256 25910)
add_mcvole_field_test(p256 26010)
add_mvole_field_test(mvole_fp_p256 p256 26110 "")
add_mvole_field_test(mvole_fp_cheat_p256 p256 26210 "cheat")
set_tests_properties(mvole_fp_cheat_p256 PROPERTIES WILL_FAIL TRUE TIMEOUT 600)
add_2party_field_test(cope p256 25040)
# A misbehaving verifier must be caught: every verifier exits 1.
add_mvole_field_test(mvole_fp_cheat fp61 24310 "cheat")
set_tests_properties(mvole_fp_cheat PROPERTIES WILL_FAIL TRUE TIMEOUT 600)

# MPFSS final check (committed equality test): the honest round, and each
# deviation aborts at the expected party with the expected message.
macro (add_mpfss_check_test _mode _field _port _who _msg)
	add_test(NAME mpfss_check_${_mode}_${_field}
		COMMAND sh "${CMAKE_SOURCE_DIR}/test/run_mpfss_check.sh" "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_mpfss_check" ${_port} ${_mode} ${_field} ${_who} "${_msg}"
		WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")
	set_tests_properties(mpfss_check_${_mode}_${_field} PROPERTIES TIMEOUT 300)
endmacro()
add_mpfss_check_test(honest   fp61 26310 0 "")
add_mpfss_check_test(xstar    fp61 26320 1 "MPFSS batch check fails")
add_mpfss_check_test(noncanon fp61 26330 1 "non-canonical value from the receiver")
add_mpfss_check_test(va       fp61 26340 1 "MPFSS batch check fails")
add_mpfss_check_test(badopen  fp61 26350 2 "opening does not match its commitment")
add_mpfss_check_test(honest   p256 26360 0 "")
add_mpfss_check_test(xstar    p256 26370 1 "MPFSS batch check fails")
add_mpfss_check_test(badopen  p256 26380 2 "opening does not match its commitment")
add_mpfss_check_test(honest   p128 27010 0 "")
add_mpfss_check_test(xstar    p128 27020 1 "MPFSS batch check fails")
add_mpfss_check_test(noncanon p128 27030 1 "non-canonical value from the receiver")

# Leftover-hash base sVOLE (vole/base_svole_lhl.h): extension fields, then
# BaseSvoleFp and BaseSvoleLhlFp side by side over every field, and receiver
# deviations that ALICE must reject. The run_mpfss_check.sh launcher is generic
# (expected party, message; "round passed" only on success).
add_test(NAME ext_field
	COMMAND "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_ext_field"
	WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")
macro (add_base_svole_test _mode _field _port _who _msg)
	add_test(NAME base_svole_${_mode}_${_field}
		COMMAND sh "${CMAKE_SOURCE_DIR}/test/run_mpfss_check.sh" "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_base_svole" ${_port} ${_mode} ${_field} ${_who} "${_msg}"
		WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")
	set_tests_properties(base_svole_${_mode}_${_field} PROPERTIES TIMEOUT 300)
endmacro()
set(_bsv_port 27110)
foreach(_f fp61 fp107 p128 p192 p25519 p256 f2k f2)
	add_base_svole_test(honest ${_f} ${_bsv_port} 0 "")
	math(EXPR _bsv_port "${_bsv_port} + 10")
endforeach()
add_base_svole_test(splitx   fp61 27210 1 "base sVOLE (LHL) check fails")
add_base_svole_test(splitx   p256 27220 1 "base sVOLE (LHL) check fails")
add_base_svole_test(splitx   f2k  27230 1 "base sVOLE (LHL) check fails")
add_base_svole_test(z        fp61 27240 1 "base sVOLE (LHL) check fails")
add_base_svole_test(z        p128 27250 1 "base sVOLE (LHL) check fails")
add_base_svole_test(z        f2   27260 1 "base sVOLE (LHL) check fails")
add_base_svole_test(noncanon fp61 27270 1 "non-canonical reply")
add_base_svole_test(noncanon p128 27280 1 "non-canonical reply")
add_base_svole_test(noncanon p256 27290 1 "non-canonical reply")

# Per-object base sVOLE choice: BaseSvoleFp and BaseSvoleLhlFp objects in one
# process, on one connection.
add_test(NAME vole_mixed
	COMMAND sh -c "B='${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_vole_mixed'; \"$B\" 1 27310 & p1=$!; \"$B\" 2 27310; r2=$?; wait $p1; r1=$?; exit $((r1 | r2))"
	WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")

# The drivers again with every VOLE object built on BaseSvoleLhlFp
# (VOLE_BASE_SVOLE=lhl, test/base_svole_choice.h); names end in _lhl. Fields
# only (the ring keeps BaseSvoleFp).
macro (set_lhl _test)
	set_tests_properties(${_test} PROPERTIES ENVIRONMENT "VOLE_BASE_SVOLE=lhl")
endmacro()
set(_lhl_port 28000)
foreach(_f fp61 fp107 p128 p192 p25519 p256 f2k)
	foreach(_d vole_fp cvole_fp)
		add_test(NAME ${_d}_${_f}_lhl
			COMMAND sh -c "B='${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_${_d}'; \"$B\" 1 ${_lhl_port} ${_f} & p1=$!; \"$B\" 2 ${_lhl_port} ${_f}; r2=$?; wait $p1; r1=$?; exit $((r1 | r2))"
			WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")
		set_lhl(${_d}_${_f}_lhl)
		math(EXPR _lhl_port "${_lhl_port} + 100")
	endforeach()
endforeach()
foreach(_f fp61 p128)
	add_test(NAME ncvole_fp_${_f}_lhl
		COMMAND sh -c "B='${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_ncvole_fp'; \"$B\" 0 ${_lhl_port} ${_f} & s=$!; \"$B\" 1 ${_lhl_port} ${_f} & a=$!; \"$B\" 2 ${_lhl_port} ${_f} & b=$!; wait $a; r1=$?; wait $b; r2=$?; wait $s; r0=$?; exit $((r0 | r1 | r2))"
		WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")
	set_lhl(ncvole_fp_${_f}_lhl)
	math(EXPR _lhl_port "${_lhl_port} + 100")
	add_test(NAME mcvole_fp_${_f}_lhl
		COMMAND sh -c "B='${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_mcvole_fp'; \"$B\" 0 ${_lhl_port} ${_f} & a=$!; \"$B\" 1 ${_lhl_port} ${_f} & b=$!; \"$B\" 2 ${_lhl_port} ${_f} & c=$!; \"$B\" 3 ${_lhl_port} ${_f} & d=$!; wait $a; r0=$?; wait $b; r1=$?; wait $c; r2=$?; wait $d; r3=$?; exit $((r0 | r1 | r2 | r3))"
		WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")
	set_lhl(mcvole_fp_${_f}_lhl)
	math(EXPR _lhl_port "${_lhl_port} + 100")
	add_mvole_field_test(mvole_fp_${_f}_lhl ${_f} ${_lhl_port} "")
	set_lhl(mvole_fp_${_f}_lhl)
	math(EXPR _lhl_port "${_lhl_port} + 100")
	add_mvole_field_test(mvole_fp_cheat_${_f}_lhl ${_f} ${_lhl_port} "cheat")
	set_lhl(mvole_fp_cheat_${_f}_lhl)
	set_tests_properties(mvole_fp_cheat_${_f}_lhl PROPERTIES WILL_FAIL TRUE TIMEOUT 600)
	math(EXPR _lhl_port "${_lhl_port} + 100")
endforeach()
add_test(NAME vole_f2_lhl
	COMMAND sh -c "B='${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_vole_f2'; \"$B\" 1 ${_lhl_port} & p1=$!; \"$B\" 2 ${_lhl_port}; r2=$?; wait $p1; r1=$?; exit $((r1 | r2))"
	WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")
set_lhl(vole_f2_lhl)
math(EXPR _lhl_port "${_lhl_port} + 100")
add_test(NAME vole_f2k_lhl
	COMMAND sh -c "B='${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/test_vole_f2k'; \"$B\" 1 ${_lhl_port} & p1=$!; \"$B\" 2 ${_lhl_port}; r2=$?; wait $p1; r1=$?; exit $((r1 | r2))"
	WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/")
set_lhl(vole_f2k_lhl)
