module mfi_lapack_gbsvx
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GBSVX.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gbsvx:sgbsvx]], [[f77_gbsvx:dgbsvx]], [[f77_gbsvx:cgbsvx]], [[f77_gbsvx:zgbsvx]].
interface mfi_gbsvx
    module procedure :: mfi_sgbsvx
    module procedure :: mfi_dgbsvx
    module procedure :: mfi_cgbsvx
    module procedure :: mfi_zgbsvx
end interface

contains

!> Modern interface for [[f77_gbsvx:f77_gbsvx]].
!> See also: [[mfi_gbsvx]], [[f77_gbsvx]].
!> Solves the general banded system \( A X = B \) and estimates the
!> reciprocal condition number and the forward/backward error bounds.
!>
!> `ab` is the band storage with `n = size(ab,2)` columns, holding `A` in
!> rows 1 to `kl+ku+1` as `ab(ku+1+i-j, j) = A(i,j)` (the LAPACK `?gbsvx`
!> convention; note this differs from [[mfi_gbsv]], which uses the
!> `2*kl+ku+1` workspace layout). `kl` defaults to `(ldab-1)/3` and `ku` to
!> `ldab-2*kl-1`; pass them explicitly when `ab` does not have
!> `2*kl+ku+1` rows.
!>
!> `b` is overwritten (and `ab` too, for `fact='N'`/`'E'`) when `equed` is
!> not `'N'` on exit; `x` receives the solution and must not alias `ab`
!> or `b`.
!>
!> `fact` is `'N'` (default, factor `ab`), `'E'` (equilibrate then factor)
!> or `'F'` (reuse `afb`/`ipiv` - and `r`/`c` for the given `equed` - from a
!> previous call). `trans` is `'N'` (default), `'T'` or `'C'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: `U(i,i)` is zero, `n+1`: singular to working precision);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_sgbsvx(ab, b, x, rcond, kl, ku, fact, trans, equed, r, c, afb, ipiv, ferr, berr, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: ab(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(out) :: x(:,:)
    real(REAL32), intent(out) :: rcond
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    character, intent(in), optional :: fact
    character :: local_fact
    character, intent(in), optional :: trans
    character :: local_trans
    character,           intent(inout), optional :: equed
    real(REAL32),         intent(inout), optional, target :: r(:), c(:)
    real(REAL32),         intent(inout), optional, target :: afb(:,:)
    integer,             intent(inout), optional, target :: ipiv(:)
    real(REAL32),         intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: local_equed
    integer :: n, ldab, lkl, lku, nrhs, ldb, ldx, ldafb, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:), local_afb(:,:)
    real(REAL32), pointer :: local_r(:), local_c(:), local_ferr(:), local_berr(:)
    integer,     pointer :: local_ipiv(:)
    integer,     pointer :: iwork(:)
    local_afb => null()
    local_ipiv => null()
    local_r => null()
    local_c => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    iwork => null()
    allocation_status = 0
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    lkl = (ldab-1)/3
    if (present(kl)) lkl = kl
    lku = 0
    if (lkl >= 0 .and. lkl <= ldab-1) lku = ldab-2*lkl-1
    if (present(ku)) lku = ku
    if (present(fact)) then
        local_fact = fact
    else
        local_fact = 'N'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(equed)) then
        local_equed = equed
    else
        local_equed = 'N'
    end if
    if (lkl < 0 .or. lkl > ldab-1 .or. lku < 0 .or. lku > ldab-1) then
        local_info = -1001
        goto 404
    end if
    if (index('NnEeFf', local_fact) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnTtCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(ab,1) < lkl+lku+1 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(afb)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(ipiv)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(r) .and. &
        (index('Rr', local_equed) > 0 .or. index('Bb', local_equed) > 0)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(c) .and. &
        (index('Cc', local_equed) > 0 .or. index('Bb', local_equed) > 0)) then
        local_info = -1001
        goto 404
    end if

    if (present(afb)) then
        if (size(afb,1) < 2*lkl+lku+1 .or. size(afb,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_afb => afb
    else
        allocate(local_afb(max(1,2*lkl+lku+1), max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    ldafb = max(1,size(local_afb,1))

    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(r)) then
        if (size(r) < n) then
            local_info = -1001
            goto 404
        end if
        local_r => r
    else
        allocate(local_r(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(c)) then
        if (size(c) < n) then
            local_info = -1001
            goto 404
        end if
        local_c => c
    else
        allocate(local_c(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(ferr)) then
        if (size(ferr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_ferr => ferr
    else
        allocate(local_ferr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(berr)) then
        if (size(berr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_berr => berr
    else
        allocate(local_berr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1,3*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(max(1,n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_gbsvx(local_fact, local_trans, n, lkl, lku, nrhs, ab, ldab, &
                      local_afb, ldafb, local_ipiv, local_equed, local_r, local_c, &
                      b, ldb, x, ldx, rcond, local_ferr, local_berr, work, iwork, &
                      local_info)

    ! Error handling
 404 continue
    if (present(equed)) equed = local_equed
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (.not. present(afb) .and. associated(local_afb)) &
        deallocate(local_afb, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (.not. present(r) .and. associated(local_r)) &
        deallocate(local_r, stat=deallocation_status)
    if (.not. present(c) .and. associated(local_c)) &
        deallocate(local_c, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbsvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbsvx:f77_gbsvx]].
!> See also: [[mfi_gbsvx]], [[f77_gbsvx]].
!> Solves the general banded system \( A X = B \) and estimates the
!> reciprocal condition number and the forward/backward error bounds.
!>
!> `ab` is the band storage with `n = size(ab,2)` columns, holding `A` in
!> rows 1 to `kl+ku+1` as `ab(ku+1+i-j, j) = A(i,j)` (the LAPACK `?gbsvx`
!> convention; note this differs from [[mfi_gbsv]], which uses the
!> `2*kl+ku+1` workspace layout). `kl` defaults to `(ldab-1)/3` and `ku` to
!> `ldab-2*kl-1`; pass them explicitly when `ab` does not have
!> `2*kl+ku+1` rows.
!>
!> `b` is overwritten (and `ab` too, for `fact='N'`/`'E'`) when `equed` is
!> not `'N'` on exit; `x` receives the solution and must not alias `ab`
!> or `b`.
!>
!> `fact` is `'N'` (default, factor `ab`), `'E'` (equilibrate then factor)
!> or `'F'` (reuse `afb`/`ipiv` - and `r`/`c` for the given `equed` - from a
!> previous call). `trans` is `'N'` (default), `'T'` or `'C'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: `U(i,i)` is zero, `n+1`: singular to working precision);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_dgbsvx(ab, b, x, rcond, kl, ku, fact, trans, equed, r, c, afb, ipiv, ferr, berr, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: ab(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(out) :: x(:,:)
    real(REAL64), intent(out) :: rcond
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    character, intent(in), optional :: fact
    character :: local_fact
    character, intent(in), optional :: trans
    character :: local_trans
    character,           intent(inout), optional :: equed
    real(REAL64),         intent(inout), optional, target :: r(:), c(:)
    real(REAL64),         intent(inout), optional, target :: afb(:,:)
    integer,             intent(inout), optional, target :: ipiv(:)
    real(REAL64),         intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: local_equed
    integer :: n, ldab, lkl, lku, nrhs, ldb, ldx, ldafb, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:), local_afb(:,:)
    real(REAL64), pointer :: local_r(:), local_c(:), local_ferr(:), local_berr(:)
    integer,     pointer :: local_ipiv(:)
    integer,     pointer :: iwork(:)
    local_afb => null()
    local_ipiv => null()
    local_r => null()
    local_c => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    iwork => null()
    allocation_status = 0
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    lkl = (ldab-1)/3
    if (present(kl)) lkl = kl
    lku = 0
    if (lkl >= 0 .and. lkl <= ldab-1) lku = ldab-2*lkl-1
    if (present(ku)) lku = ku
    if (present(fact)) then
        local_fact = fact
    else
        local_fact = 'N'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(equed)) then
        local_equed = equed
    else
        local_equed = 'N'
    end if
    if (lkl < 0 .or. lkl > ldab-1 .or. lku < 0 .or. lku > ldab-1) then
        local_info = -1001
        goto 404
    end if
    if (index('NnEeFf', local_fact) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnTtCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(ab,1) < lkl+lku+1 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(afb)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(ipiv)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(r) .and. &
        (index('Rr', local_equed) > 0 .or. index('Bb', local_equed) > 0)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(c) .and. &
        (index('Cc', local_equed) > 0 .or. index('Bb', local_equed) > 0)) then
        local_info = -1001
        goto 404
    end if

    if (present(afb)) then
        if (size(afb,1) < 2*lkl+lku+1 .or. size(afb,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_afb => afb
    else
        allocate(local_afb(max(1,2*lkl+lku+1), max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    ldafb = max(1,size(local_afb,1))

    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(r)) then
        if (size(r) < n) then
            local_info = -1001
            goto 404
        end if
        local_r => r
    else
        allocate(local_r(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(c)) then
        if (size(c) < n) then
            local_info = -1001
            goto 404
        end if
        local_c => c
    else
        allocate(local_c(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(ferr)) then
        if (size(ferr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_ferr => ferr
    else
        allocate(local_ferr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(berr)) then
        if (size(berr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_berr => berr
    else
        allocate(local_berr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1,3*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(max(1,n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_gbsvx(local_fact, local_trans, n, lkl, lku, nrhs, ab, ldab, &
                      local_afb, ldafb, local_ipiv, local_equed, local_r, local_c, &
                      b, ldb, x, ldx, rcond, local_ferr, local_berr, work, iwork, &
                      local_info)

    ! Error handling
 404 continue
    if (present(equed)) equed = local_equed
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (.not. present(afb) .and. associated(local_afb)) &
        deallocate(local_afb, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (.not. present(r) .and. associated(local_r)) &
        deallocate(local_r, stat=deallocation_status)
    if (.not. present(c) .and. associated(local_c)) &
        deallocate(local_c, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbsvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbsvx:f77_gbsvx]].
!> See also: [[mfi_gbsvx]], [[f77_gbsvx]].
!> Solves the general banded system \( A X = B \) and estimates the
!> reciprocal condition number and the forward/backward error bounds.
!>
!> `ab` is the band storage with `n = size(ab,2)` columns, holding `A` in
!> rows 1 to `kl+ku+1` as `ab(ku+1+i-j, j) = A(i,j)` (the LAPACK `?gbsvx`
!> convention; note this differs from [[mfi_gbsv]], which uses the
!> `2*kl+ku+1` workspace layout). `kl` defaults to `(ldab-1)/3` and `ku` to
!> `ldab-2*kl-1`; pass them explicitly when `ab` does not have
!> `2*kl+ku+1` rows.
!>
!> `b` is overwritten (and `ab` too, for `fact='N'`/`'E'`) when `equed` is
!> not `'N'` on exit; `x` receives the solution and must not alias `ab`
!> or `b`.
!>
!> `fact` is `'N'` (default, factor `ab`), `'E'` (equilibrate then factor)
!> or `'F'` (reuse `afb`/`ipiv` - and `r`/`c` for the given `equed` - from a
!> previous call). `trans` is `'N'` (default), `'T'` or `'C'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: `U(i,i)` is zero, `n+1`: singular to working precision);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_cgbsvx(ab, b, x, rcond, kl, ku, fact, trans, equed, r, c, afb, ipiv, ferr, berr, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ab(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    complex(REAL32), intent(out) :: x(:,:)
    real(REAL32), intent(out) :: rcond
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    character, intent(in), optional :: fact
    character :: local_fact
    character, intent(in), optional :: trans
    character :: local_trans
    character,           intent(inout), optional :: equed
    real(REAL32),         intent(inout), optional, target :: r(:), c(:)
    complex(REAL32),         intent(inout), optional, target :: afb(:,:)
    integer,             intent(inout), optional, target :: ipiv(:)
    real(REAL32),         intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: local_equed
    integer :: n, ldab, lkl, lku, nrhs, ldb, ldx, ldafb, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:), local_afb(:,:)
    real(REAL32), pointer :: local_r(:), local_c(:), local_ferr(:), local_berr(:)
    integer,     pointer :: local_ipiv(:)
    real(REAL32), pointer :: rwork(:)
    local_afb => null()
    local_ipiv => null()
    local_r => null()
    local_c => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    lkl = (ldab-1)/3
    if (present(kl)) lkl = kl
    lku = 0
    if (lkl >= 0 .and. lkl <= ldab-1) lku = ldab-2*lkl-1
    if (present(ku)) lku = ku
    if (present(fact)) then
        local_fact = fact
    else
        local_fact = 'N'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(equed)) then
        local_equed = equed
    else
        local_equed = 'N'
    end if
    if (lkl < 0 .or. lkl > ldab-1 .or. lku < 0 .or. lku > ldab-1) then
        local_info = -1001
        goto 404
    end if
    if (index('NnEeFf', local_fact) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnTtCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(ab,1) < lkl+lku+1 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(afb)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(ipiv)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(r) .and. &
        (index('Rr', local_equed) > 0 .or. index('Bb', local_equed) > 0)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(c) .and. &
        (index('Cc', local_equed) > 0 .or. index('Bb', local_equed) > 0)) then
        local_info = -1001
        goto 404
    end if

    if (present(afb)) then
        if (size(afb,1) < 2*lkl+lku+1 .or. size(afb,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_afb => afb
    else
        allocate(local_afb(max(1,2*lkl+lku+1), max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    ldafb = max(1,size(local_afb,1))

    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(r)) then
        if (size(r) < n) then
            local_info = -1001
            goto 404
        end if
        local_r => r
    else
        allocate(local_r(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(c)) then
        if (size(c) < n) then
            local_info = -1001
            goto 404
        end if
        local_c => c
    else
        allocate(local_c(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(ferr)) then
        if (size(ferr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_ferr => ferr
    else
        allocate(local_ferr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(berr)) then
        if (size(berr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_berr => berr
    else
        allocate(local_berr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(max(1,n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_gbsvx(local_fact, local_trans, n, lkl, lku, nrhs, ab, ldab, &
                      local_afb, ldafb, local_ipiv, local_equed, local_r, local_c, &
                      b, ldb, x, ldx, rcond, local_ferr, local_berr, work, rwork, &
                      local_info)

    ! Error handling
 404 continue
    if (present(equed)) equed = local_equed
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(afb) .and. associated(local_afb)) &
        deallocate(local_afb, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (.not. present(r) .and. associated(local_r)) &
        deallocate(local_r, stat=deallocation_status)
    if (.not. present(c) .and. associated(local_c)) &
        deallocate(local_c, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbsvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbsvx:f77_gbsvx]].
!> See also: [[mfi_gbsvx]], [[f77_gbsvx]].
!> Solves the general banded system \( A X = B \) and estimates the
!> reciprocal condition number and the forward/backward error bounds.
!>
!> `ab` is the band storage with `n = size(ab,2)` columns, holding `A` in
!> rows 1 to `kl+ku+1` as `ab(ku+1+i-j, j) = A(i,j)` (the LAPACK `?gbsvx`
!> convention; note this differs from [[mfi_gbsv]], which uses the
!> `2*kl+ku+1` workspace layout). `kl` defaults to `(ldab-1)/3` and `ku` to
!> `ldab-2*kl-1`; pass them explicitly when `ab` does not have
!> `2*kl+ku+1` rows.
!>
!> `b` is overwritten (and `ab` too, for `fact='N'`/`'E'`) when `equed` is
!> not `'N'` on exit; `x` receives the solution and must not alias `ab`
!> or `b`.
!>
!> `fact` is `'N'` (default, factor `ab`), `'E'` (equilibrate then factor)
!> or `'F'` (reuse `afb`/`ipiv` - and `r`/`c` for the given `equed` - from a
!> previous call). `trans` is `'N'` (default), `'T'` or `'C'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: `U(i,i)` is zero, `n+1`: singular to working precision);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_zgbsvx(ab, b, x, rcond, kl, ku, fact, trans, equed, r, c, afb, ipiv, ferr, berr, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ab(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    complex(REAL64), intent(out) :: x(:,:)
    real(REAL64), intent(out) :: rcond
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    character, intent(in), optional :: fact
    character :: local_fact
    character, intent(in), optional :: trans
    character :: local_trans
    character,           intent(inout), optional :: equed
    real(REAL64),         intent(inout), optional, target :: r(:), c(:)
    complex(REAL64),         intent(inout), optional, target :: afb(:,:)
    integer,             intent(inout), optional, target :: ipiv(:)
    real(REAL64),         intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: local_equed
    integer :: n, ldab, lkl, lku, nrhs, ldb, ldx, ldafb, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:), local_afb(:,:)
    real(REAL64), pointer :: local_r(:), local_c(:), local_ferr(:), local_berr(:)
    integer,     pointer :: local_ipiv(:)
    real(REAL64), pointer :: rwork(:)
    local_afb => null()
    local_ipiv => null()
    local_r => null()
    local_c => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    lkl = (ldab-1)/3
    if (present(kl)) lkl = kl
    lku = 0
    if (lkl >= 0 .and. lkl <= ldab-1) lku = ldab-2*lkl-1
    if (present(ku)) lku = ku
    if (present(fact)) then
        local_fact = fact
    else
        local_fact = 'N'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(equed)) then
        local_equed = equed
    else
        local_equed = 'N'
    end if
    if (lkl < 0 .or. lkl > ldab-1 .or. lku < 0 .or. lku > ldab-1) then
        local_info = -1001
        goto 404
    end if
    if (index('NnEeFf', local_fact) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnTtCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(ab,1) < lkl+lku+1 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(afb)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(ipiv)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(r) .and. &
        (index('Rr', local_equed) > 0 .or. index('Bb', local_equed) > 0)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(c) .and. &
        (index('Cc', local_equed) > 0 .or. index('Bb', local_equed) > 0)) then
        local_info = -1001
        goto 404
    end if

    if (present(afb)) then
        if (size(afb,1) < 2*lkl+lku+1 .or. size(afb,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_afb => afb
    else
        allocate(local_afb(max(1,2*lkl+lku+1), max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    ldafb = max(1,size(local_afb,1))

    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(r)) then
        if (size(r) < n) then
            local_info = -1001
            goto 404
        end if
        local_r => r
    else
        allocate(local_r(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(c)) then
        if (size(c) < n) then
            local_info = -1001
            goto 404
        end if
        local_c => c
    else
        allocate(local_c(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(ferr)) then
        if (size(ferr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_ferr => ferr
    else
        allocate(local_ferr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(berr)) then
        if (size(berr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_berr => berr
    else
        allocate(local_berr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(max(1,n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_gbsvx(local_fact, local_trans, n, lkl, lku, nrhs, ab, ldab, &
                      local_afb, ldafb, local_ipiv, local_equed, local_r, local_c, &
                      b, ldb, x, ldx, rcond, local_ferr, local_berr, work, rwork, &
                      local_info)

    ! Error handling
 404 continue
    if (present(equed)) equed = local_equed
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(afb) .and. associated(local_afb)) &
        deallocate(local_afb, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (.not. present(r) .and. associated(local_r)) &
        deallocate(local_r, stat=deallocation_status)
    if (.not. present(c) .and. associated(local_c)) &
        deallocate(local_c, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbsvx', local_info)
    end if
end subroutine
end module

