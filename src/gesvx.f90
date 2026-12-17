module mfi_lapack_gesvx
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GESVX.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gesvx:sgesvx]], [[f77_gesvx:dgesvx]], [[f77_gesvx:cgesvx]], [[f77_gesvx:zgesvx]].
interface mfi_gesvx
    module procedure :: mfi_sgesvx
    module procedure :: mfi_dgesvx
    module procedure :: mfi_cgesvx
    module procedure :: mfi_zgesvx
end interface

contains

!> Modern interface for [[f77_gesvx:f77_gesvx]].
!> See also: [[mfi_gesvx]], [[f77_gesvx]].
!> Solves the linear system \( A X = B \) for a general matrix and
!> estimates the reciprocal condition number and the forward/backward
!> error bounds of the solution.
!>
!> `a` and `b` are overwritten; when `equed` is not `'N'` on exit they hold
!> the equilibrated system. `x` receives the solution and must not alias
!> `a` or `b` (LAPACK solves into `x` and then refines it against `a`/`b`,
!> so aliasing silently corrupts the solution and the error bounds).
!>
!> `fact` selects the factorization path (upper case, as in LAPACK):
!> `'N'` factor `a`, `'E'` equilibrate then factor `a`, `'F'` reuse
!> `af`/`ipiv` (and `r`/`c` when `equed` is `'R'`, `'C'` or `'B'`) from a
!> previous call. `trans` is `'N'`, `'T'` or `'C'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: `U(i,i)` is zero, `n+1`: singular to working precision);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_sgesvx(a, b, x, rcond, fact, trans, equed, r, c, af, ipiv, ferr, berr, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(out) :: x(:,:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: fact
    character :: local_fact
    character, intent(in), optional :: trans
    character :: local_trans
    character,           intent(inout), optional :: equed
    real(REAL32),         intent(inout), optional, target :: r(:), c(:)
    real(REAL32),         intent(inout), optional, target :: af(:,:)
    integer,             intent(inout), optional, target :: ipiv(:)
    real(REAL32),         intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: local_equed
    integer :: n, nrhs, lda, ldaf, ldb, ldx, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:), local_af(:,:)
    real(REAL32), pointer :: local_r(:), local_c(:), local_ferr(:), local_berr(:)
    integer,     pointer :: local_ipiv(:)
    integer,     pointer :: iwork(:)
    local_af => null()
    local_ipiv => null()
    local_r => null()
    local_c => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    iwork => null()
    allocation_status = 0
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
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
    if (size(a,1) < n .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(af)) then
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

    if (present(af)) then
        if (size(af,1) < n .or. size(af,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_af => af
    else
        allocate(local_af(max(1,n), max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    ldaf = max(1,size(local_af,1))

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
    allocate(work(max(1,4*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(max(1,n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_gesvx(local_fact, local_trans, n, nrhs, a, lda, local_af, ldaf, &
                      local_ipiv, local_equed, local_r, local_c, b, ldb, x, ldx, &
                      rcond, local_ferr, local_berr, work, iwork, local_info)

    ! Error handling
 404 continue
    if (present(equed)) equed = local_equed
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (.not. present(af) .and. associated(local_af)) &
        deallocate(local_af, stat=deallocation_status)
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
        call mfi_error('f77_gesvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesvx:f77_gesvx]].
!> See also: [[mfi_gesvx]], [[f77_gesvx]].
!> Solves the linear system \( A X = B \) for a general matrix and
!> estimates the reciprocal condition number and the forward/backward
!> error bounds of the solution.
!>
!> `a` and `b` are overwritten; when `equed` is not `'N'` on exit they hold
!> the equilibrated system. `x` receives the solution and must not alias
!> `a` or `b` (LAPACK solves into `x` and then refines it against `a`/`b`,
!> so aliasing silently corrupts the solution and the error bounds).
!>
!> `fact` selects the factorization path (upper case, as in LAPACK):
!> `'N'` factor `a`, `'E'` equilibrate then factor `a`, `'F'` reuse
!> `af`/`ipiv` (and `r`/`c` when `equed` is `'R'`, `'C'` or `'B'`) from a
!> previous call. `trans` is `'N'`, `'T'` or `'C'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: `U(i,i)` is zero, `n+1`: singular to working precision);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_dgesvx(a, b, x, rcond, fact, trans, equed, r, c, af, ipiv, ferr, berr, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(out) :: x(:,:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: fact
    character :: local_fact
    character, intent(in), optional :: trans
    character :: local_trans
    character,           intent(inout), optional :: equed
    real(REAL64),         intent(inout), optional, target :: r(:), c(:)
    real(REAL64),         intent(inout), optional, target :: af(:,:)
    integer,             intent(inout), optional, target :: ipiv(:)
    real(REAL64),         intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: local_equed
    integer :: n, nrhs, lda, ldaf, ldb, ldx, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:), local_af(:,:)
    real(REAL64), pointer :: local_r(:), local_c(:), local_ferr(:), local_berr(:)
    integer,     pointer :: local_ipiv(:)
    integer,     pointer :: iwork(:)
    local_af => null()
    local_ipiv => null()
    local_r => null()
    local_c => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    iwork => null()
    allocation_status = 0
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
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
    if (size(a,1) < n .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(af)) then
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

    if (present(af)) then
        if (size(af,1) < n .or. size(af,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_af => af
    else
        allocate(local_af(max(1,n), max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    ldaf = max(1,size(local_af,1))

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
    allocate(work(max(1,4*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(max(1,n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_gesvx(local_fact, local_trans, n, nrhs, a, lda, local_af, ldaf, &
                      local_ipiv, local_equed, local_r, local_c, b, ldb, x, ldx, &
                      rcond, local_ferr, local_berr, work, iwork, local_info)

    ! Error handling
 404 continue
    if (present(equed)) equed = local_equed
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (.not. present(af) .and. associated(local_af)) &
        deallocate(local_af, stat=deallocation_status)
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
        call mfi_error('f77_gesvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesvx:f77_gesvx]].
!> See also: [[mfi_gesvx]], [[f77_gesvx]].
!> Solves the linear system \( A X = B \) for a general matrix and
!> estimates the reciprocal condition number and the forward/backward
!> error bounds of the solution.
!>
!> `a` and `b` are overwritten; when `equed` is not `'N'` on exit they hold
!> the equilibrated system. `x` receives the solution and must not alias
!> `a` or `b` (LAPACK solves into `x` and then refines it against `a`/`b`,
!> so aliasing silently corrupts the solution and the error bounds).
!>
!> `fact` selects the factorization path (upper case, as in LAPACK):
!> `'N'` factor `a`, `'E'` equilibrate then factor `a`, `'F'` reuse
!> `af`/`ipiv` (and `r`/`c` when `equed` is `'R'`, `'C'` or `'B'`) from a
!> previous call. `trans` is `'N'`, `'T'` or `'C'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: `U(i,i)` is zero, `n+1`: singular to working precision);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_cgesvx(a, b, x, rcond, fact, trans, equed, r, c, af, ipiv, ferr, berr, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    complex(REAL32), intent(out) :: x(:,:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: fact
    character :: local_fact
    character, intent(in), optional :: trans
    character :: local_trans
    character,           intent(inout), optional :: equed
    real(REAL32),         intent(inout), optional, target :: r(:), c(:)
    complex(REAL32),         intent(inout), optional, target :: af(:,:)
    integer,             intent(inout), optional, target :: ipiv(:)
    real(REAL32),         intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: local_equed
    integer :: n, nrhs, lda, ldaf, ldb, ldx, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:), local_af(:,:)
    real(REAL32), pointer :: local_r(:), local_c(:), local_ferr(:), local_berr(:)
    integer,     pointer :: local_ipiv(:)
    real(REAL32), pointer :: rwork(:)
    local_af => null()
    local_ipiv => null()
    local_r => null()
    local_c => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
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
    if (size(a,1) < n .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(af)) then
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

    if (present(af)) then
        if (size(af,1) < n .or. size(af,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_af => af
    else
        allocate(local_af(max(1,n), max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    ldaf = max(1,size(local_af,1))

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
        allocate(rwork(max(1,2*n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_gesvx(local_fact, local_trans, n, nrhs, a, lda, local_af, ldaf, &
                      local_ipiv, local_equed, local_r, local_c, b, ldb, x, ldx, &
                      rcond, local_ferr, local_berr, work, rwork, local_info)

    ! Error handling
 404 continue
    if (present(equed)) equed = local_equed
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(af) .and. associated(local_af)) &
        deallocate(local_af, stat=deallocation_status)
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
        call mfi_error('f77_gesvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesvx:f77_gesvx]].
!> See also: [[mfi_gesvx]], [[f77_gesvx]].
!> Solves the linear system \( A X = B \) for a general matrix and
!> estimates the reciprocal condition number and the forward/backward
!> error bounds of the solution.
!>
!> `a` and `b` are overwritten; when `equed` is not `'N'` on exit they hold
!> the equilibrated system. `x` receives the solution and must not alias
!> `a` or `b` (LAPACK solves into `x` and then refines it against `a`/`b`,
!> so aliasing silently corrupts the solution and the error bounds).
!>
!> `fact` selects the factorization path (upper case, as in LAPACK):
!> `'N'` factor `a`, `'E'` equilibrate then factor `a`, `'F'` reuse
!> `af`/`ipiv` (and `r`/`c` when `equed` is `'R'`, `'C'` or `'B'`) from a
!> previous call. `trans` is `'N'`, `'T'` or `'C'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: `U(i,i)` is zero, `n+1`: singular to working precision);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_zgesvx(a, b, x, rcond, fact, trans, equed, r, c, af, ipiv, ferr, berr, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    complex(REAL64), intent(out) :: x(:,:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: fact
    character :: local_fact
    character, intent(in), optional :: trans
    character :: local_trans
    character,           intent(inout), optional :: equed
    real(REAL64),         intent(inout), optional, target :: r(:), c(:)
    complex(REAL64),         intent(inout), optional, target :: af(:,:)
    integer,             intent(inout), optional, target :: ipiv(:)
    real(REAL64),         intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: local_equed
    integer :: n, nrhs, lda, ldaf, ldb, ldx, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:), local_af(:,:)
    real(REAL64), pointer :: local_r(:), local_c(:), local_ferr(:), local_berr(:)
    integer,     pointer :: local_ipiv(:)
    real(REAL64), pointer :: rwork(:)
    local_af => null()
    local_ipiv => null()
    local_r => null()
    local_c => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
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
    if (size(a,1) < n .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(af)) then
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

    if (present(af)) then
        if (size(af,1) < n .or. size(af,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_af => af
    else
        allocate(local_af(max(1,n), max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    ldaf = max(1,size(local_af,1))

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
        allocate(rwork(max(1,2*n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_gesvx(local_fact, local_trans, n, nrhs, a, lda, local_af, ldaf, &
                      local_ipiv, local_equed, local_r, local_c, b, ldb, x, ldx, &
                      rcond, local_ferr, local_berr, work, rwork, local_info)

    ! Error handling
 404 continue
    if (present(equed)) equed = local_equed
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(af) .and. associated(local_af)) &
        deallocate(local_af, stat=deallocation_status)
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
        call mfi_error('f77_gesvx', local_info)
    end if
end subroutine
end module

