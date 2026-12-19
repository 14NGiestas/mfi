module mfi_lapack_bdsqr
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for BDSQR.
!> Supports s, d, c, z.
!> See also:
!> [[f77_bdsqr:sbdsqr]], [[f77_bdsqr:dbdsqr]], [[f77_bdsqr:cbdsqr]], [[f77_bdsqr:zbdsqr]].
interface mfi_bdsqr
    module procedure :: mfi_sbdsqr
    module procedure :: mfi_dbdsqr
    module procedure :: mfi_cbdsqr
    module procedure :: mfi_zbdsqr
end interface

contains

!> Modern interface for [[f77_bdsqr:f77_bdsqr]].
!> See also: [[mfi_bdsqr]], [[f77_bdsqr]].
!> Computes the SVD of a bidiagonal matrix (diagonal `d`, off-diagonal
!> `e`) and applies the rotations to the matrices of singular vectors
!> supplied.
!>
!> `vt` (at least `n` rows) is required; `u` (at least `n` columns) and
!> `c` (at least `n` rows) are optional inout matrices: `vt` is overwritten by
!> \( P^T VT \), `u` by \( U Q \) and `c` by \( Q^T C \). `uplo` selects
!> the stored triangle (`'U'` by default).
!>
!> `n = size(d)`. `info` follows the LAPACK convention; MFI's own errors
!> are `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
!> When `info` is absent only MFI's own errors abort the program; LAPACK's
!> non-convergence info is discarded.
pure subroutine mfi_sbdsqr(d, e, vt, uplo, u, c, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: e(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(REAL32), intent(inout), target :: vt(:,:)
    real(REAL32), intent(inout), optional, target :: u(:,:), c(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ncvt, nru, ncc, ldvt, ldu, ldc, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    real(REAL32), pointer :: pvt(:,:), pu(:,:), pc(:,:)
    real(REAL32), target :: vt_dummy(1,1), u_dummy(1,1), c_dummy(1,1)
    work => null()
    pvt => null()
    pu => null()
    pc => null()
    n = size(d)
    if (size(e) < n-1) then
        local_info = -1001
        goto 404
    end if
    ncvt = 0
    ldvt = 1
    if (n > 0 .and. size(vt,1) < n) then
        local_info = -1001
        goto 404
    end if
    ncvt = size(vt,2)
    ldvt = max(1, size(vt,1))
    pvt => vt
    nru = 0
    ldu = 1
    if (present(u)) then
        if (n > 0 .and. size(u,2) < n) then
            local_info = -1001
            goto 404
        end if
        nru = size(u,1)
        ldu = max(1, size(u,1))
        pu => u
    else
        pu => u_dummy
    end if
    ncc = 0
    ldc = 1
    if (present(c)) then
        if (n > 0 .and. size(c,1) < n) then
            local_info = -1001
            goto 404
        end if
        ncc = size(c,2)
        ldc = max(1, size(c,1))
        pc => c
    else
        pc => c_dummy
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,4*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_bdsqr(local_uplo, n, ncvt, nru, ncc, d, e, pvt, ldvt, pu, ldu, &
                          pc, ldc, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_bdsqr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_bdsqr:f77_bdsqr]].
!> See also: [[mfi_bdsqr]], [[f77_bdsqr]].
!> Computes the SVD of a bidiagonal matrix (diagonal `d`, off-diagonal
!> `e`) and applies the rotations to the matrices of singular vectors
!> supplied.
!>
!> `vt` (at least `n` rows) is required; `u` (at least `n` columns) and
!> `c` (at least `n` rows) are optional inout matrices: `vt` is overwritten by
!> \( P^T VT \), `u` by \( U Q \) and `c` by \( Q^T C \). `uplo` selects
!> the stored triangle (`'U'` by default).
!>
!> `n = size(d)`. `info` follows the LAPACK convention; MFI's own errors
!> are `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
!> When `info` is absent only MFI's own errors abort the program; LAPACK's
!> non-convergence info is discarded.
pure subroutine mfi_dbdsqr(d, e, vt, uplo, u, c, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: e(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(REAL64), intent(inout), target :: vt(:,:)
    real(REAL64), intent(inout), optional, target :: u(:,:), c(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ncvt, nru, ncc, ldvt, ldu, ldc, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    real(REAL64), pointer :: pvt(:,:), pu(:,:), pc(:,:)
    real(REAL64), target :: vt_dummy(1,1), u_dummy(1,1), c_dummy(1,1)
    work => null()
    pvt => null()
    pu => null()
    pc => null()
    n = size(d)
    if (size(e) < n-1) then
        local_info = -1001
        goto 404
    end if
    ncvt = 0
    ldvt = 1
    if (n > 0 .and. size(vt,1) < n) then
        local_info = -1001
        goto 404
    end if
    ncvt = size(vt,2)
    ldvt = max(1, size(vt,1))
    pvt => vt
    nru = 0
    ldu = 1
    if (present(u)) then
        if (n > 0 .and. size(u,2) < n) then
            local_info = -1001
            goto 404
        end if
        nru = size(u,1)
        ldu = max(1, size(u,1))
        pu => u
    else
        pu => u_dummy
    end if
    ncc = 0
    ldc = 1
    if (present(c)) then
        if (n > 0 .and. size(c,1) < n) then
            local_info = -1001
            goto 404
        end if
        ncc = size(c,2)
        ldc = max(1, size(c,1))
        pc => c
    else
        pc => c_dummy
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,4*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_bdsqr(local_uplo, n, ncvt, nru, ncc, d, e, pvt, ldvt, pu, ldu, &
                          pc, ldc, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_bdsqr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_bdsqr:f77_bdsqr]].
!> See also: [[mfi_bdsqr]], [[f77_bdsqr]].
!> Computes the SVD of a bidiagonal matrix (diagonal `d`, off-diagonal
!> `e`) and applies the rotations to the matrices of singular vectors
!> supplied.
!>
!> `vt` (at least `n` rows) is required; `u` (at least `n` columns) and
!> `c` (at least `n` rows) are optional inout matrices: `vt` is overwritten by
!> \( P^T VT \), `u` by \( U Q \) and `c` by \( Q^T C \). `uplo` selects
!> the stored triangle (`'U'` by default).
!>
!> `n = size(d)`. `info` follows the LAPACK convention; MFI's own errors
!> are `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
!> When `info` is absent only MFI's own errors abort the program; LAPACK's
!> non-convergence info is discarded.
pure subroutine mfi_cbdsqr(d, e, vt, uplo, u, c, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: e(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    complex(REAL32), intent(inout), target :: vt(:,:)
    complex(REAL32), intent(inout), optional, target :: u(:,:), c(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ncvt, nru, ncc, ldvt, ldu, ldc, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    complex(REAL32), pointer :: pvt(:,:), pu(:,:), pc(:,:)
    complex(REAL32), target :: vt_dummy(1,1), u_dummy(1,1), c_dummy(1,1)
    work => null()
    pvt => null()
    pu => null()
    pc => null()
    n = size(d)
    if (size(e) < n-1) then
        local_info = -1001
        goto 404
    end if
    ncvt = 0
    ldvt = 1
    if (n > 0 .and. size(vt,1) < n) then
        local_info = -1001
        goto 404
    end if
    ncvt = size(vt,2)
    ldvt = max(1, size(vt,1))
    pvt => vt
    nru = 0
    ldu = 1
    if (present(u)) then
        if (n > 0 .and. size(u,2) < n) then
            local_info = -1001
            goto 404
        end if
        nru = size(u,1)
        ldu = max(1, size(u,1))
        pu => u
    else
        pu => u_dummy
    end if
    ncc = 0
    ldc = 1
    if (present(c)) then
        if (n > 0 .and. size(c,1) < n) then
            local_info = -1001
            goto 404
        end if
        ncc = size(c,2)
        ldc = max(1, size(c,1))
        pc => c
    else
        pc => c_dummy
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,4*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_bdsqr(local_uplo, n, ncvt, nru, ncc, d, e, pvt, ldvt, pu, ldu, &
                          pc, ldc, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_bdsqr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_bdsqr:f77_bdsqr]].
!> See also: [[mfi_bdsqr]], [[f77_bdsqr]].
!> Computes the SVD of a bidiagonal matrix (diagonal `d`, off-diagonal
!> `e`) and applies the rotations to the matrices of singular vectors
!> supplied.
!>
!> `vt` (at least `n` rows) is required; `u` (at least `n` columns) and
!> `c` (at least `n` rows) are optional inout matrices: `vt` is overwritten by
!> \( P^T VT \), `u` by \( U Q \) and `c` by \( Q^T C \). `uplo` selects
!> the stored triangle (`'U'` by default).
!>
!> `n = size(d)`. `info` follows the LAPACK convention; MFI's own errors
!> are `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
!> When `info` is absent only MFI's own errors abort the program; LAPACK's
!> non-convergence info is discarded.
pure subroutine mfi_zbdsqr(d, e, vt, uplo, u, c, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: e(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    complex(REAL64), intent(inout), target :: vt(:,:)
    complex(REAL64), intent(inout), optional, target :: u(:,:), c(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ncvt, nru, ncc, ldvt, ldu, ldc, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    complex(REAL64), pointer :: pvt(:,:), pu(:,:), pc(:,:)
    complex(REAL64), target :: vt_dummy(1,1), u_dummy(1,1), c_dummy(1,1)
    work => null()
    pvt => null()
    pu => null()
    pc => null()
    n = size(d)
    if (size(e) < n-1) then
        local_info = -1001
        goto 404
    end if
    ncvt = 0
    ldvt = 1
    if (n > 0 .and. size(vt,1) < n) then
        local_info = -1001
        goto 404
    end if
    ncvt = size(vt,2)
    ldvt = max(1, size(vt,1))
    pvt => vt
    nru = 0
    ldu = 1
    if (present(u)) then
        if (n > 0 .and. size(u,2) < n) then
            local_info = -1001
            goto 404
        end if
        nru = size(u,1)
        ldu = max(1, size(u,1))
        pu => u
    else
        pu => u_dummy
    end if
    ncc = 0
    ldc = 1
    if (present(c)) then
        if (n > 0 .and. size(c,1) < n) then
            local_info = -1001
            goto 404
        end if
        ncc = size(c,2)
        ldc = max(1, size(c,1))
        pc => c
    else
        pc => c_dummy
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,4*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_bdsqr(local_uplo, n, ncvt, nru, ncc, d, e, pvt, ldvt, pu, ldu, &
                          pc, ldc, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_bdsqr', local_info)
    end if
end subroutine
end module

