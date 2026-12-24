module mfi_lapack_trexc
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for TREXC.
!> Supports s, d, c, z.
!> See also:
!> [[f77_trexc:strexc]], [[f77_trexc:dtrexc]], [[f77_trexc:ctrexc]], [[f77_trexc:ztrexc]].
interface mfi_trexc
    module procedure :: mfi_strexc
    module procedure :: mfi_dtrexc
    module procedure :: mfi_ctrexc
    module procedure :: mfi_ztrexc
end interface

contains

!> Modern interface for [[f77_trexc:f77_trexc]].
!> See also: [[mfi_trexc]], [[f77_trexc]].
!> Reorders the Schur factorization \( A = Q T Q^H \) so that the diagonal
!> block (real) or element (complex) of `t` with row index `ifst` is moved
!> to row `ilst`, by an orthogonal/unitary similarity transformation.
!>
!> `t` is the Schur form (upper quasi-triangular for real types, upper
!> triangular for complex) and is updated in place. `ifst` and `ilst` are
!> 1-based indices (inout): on exit they may be adjusted to point to the
!> first row of the affected block (real 2x2 blocks).
!>
!> If `q` is present it is updated with the Schur vectors (`compq='V'`);
!> otherwise the vectors are not updated (`compq='N'`). `q` may be passed
!> without `compq` to request updating.
!>
!> `info` follows the LAPACK convention (negative: invalid argument; for
!> real types `info == 1` means two adjacent blocks were too close to
!> swap); MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_strexc(t, ifst, ilst, q, compq, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: t(:,:)
    integer, intent(inout) :: ifst
    integer, intent(inout) :: ilst
    real(REAL32), intent(inout), optional, target :: q(:,:)
    character, intent(in), optional :: compq
    character :: local_compq
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldt, ldq, allocation_status
    integer :: deallocation_status
    real(REAL32), target :: l_q(1,1)
    real(REAL32), pointer :: local_q(:,:)
    real(REAL32), pointer :: work(:)
    work => null()
    local_q => null()
    n = size(t,2)
    ldt = max(1,size(t,1))
    if (size(t,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(q)) then
        if (size(q,1) < n .or. size(q,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_q => q
        ldq = max(1,size(q,1))
    else
        local_q => l_q
        ldq = 1
    end if
    if (present(compq)) then
        local_compq = compq
    else if (present(q)) then
        local_compq = 'V'
    else
        local_compq = 'N'
    end if
    if (index('VvNn', local_compq) == 0) then
        local_info = -1001
        goto 404
    end if
    if ((local_compq == 'V' .or. local_compq == 'v') .and. .not. present(q)) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_trexc(local_compq, n, t, ldt, local_q, ldq, ifst, ilst, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trexc', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trexc:f77_trexc]].
!> See also: [[mfi_trexc]], [[f77_trexc]].
!> Reorders the Schur factorization \( A = Q T Q^H \) so that the diagonal
!> block (real) or element (complex) of `t` with row index `ifst` is moved
!> to row `ilst`, by an orthogonal/unitary similarity transformation.
!>
!> `t` is the Schur form (upper quasi-triangular for real types, upper
!> triangular for complex) and is updated in place. `ifst` and `ilst` are
!> 1-based indices (inout): on exit they may be adjusted to point to the
!> first row of the affected block (real 2x2 blocks).
!>
!> If `q` is present it is updated with the Schur vectors (`compq='V'`);
!> otherwise the vectors are not updated (`compq='N'`). `q` may be passed
!> without `compq` to request updating.
!>
!> `info` follows the LAPACK convention (negative: invalid argument; for
!> real types `info == 1` means two adjacent blocks were too close to
!> swap); MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_dtrexc(t, ifst, ilst, q, compq, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: t(:,:)
    integer, intent(inout) :: ifst
    integer, intent(inout) :: ilst
    real(REAL64), intent(inout), optional, target :: q(:,:)
    character, intent(in), optional :: compq
    character :: local_compq
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldt, ldq, allocation_status
    integer :: deallocation_status
    real(REAL64), target :: l_q(1,1)
    real(REAL64), pointer :: local_q(:,:)
    real(REAL64), pointer :: work(:)
    work => null()
    local_q => null()
    n = size(t,2)
    ldt = max(1,size(t,1))
    if (size(t,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(q)) then
        if (size(q,1) < n .or. size(q,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_q => q
        ldq = max(1,size(q,1))
    else
        local_q => l_q
        ldq = 1
    end if
    if (present(compq)) then
        local_compq = compq
    else if (present(q)) then
        local_compq = 'V'
    else
        local_compq = 'N'
    end if
    if (index('VvNn', local_compq) == 0) then
        local_info = -1001
        goto 404
    end if
    if ((local_compq == 'V' .or. local_compq == 'v') .and. .not. present(q)) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_trexc(local_compq, n, t, ldt, local_q, ldq, ifst, ilst, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trexc', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trexc:f77_trexc]].
!> See also: [[mfi_trexc]], [[f77_trexc]].
!> Reorders the Schur factorization \( A = Q T Q^H \) so that the diagonal
!> block (real) or element (complex) of `t` with row index `ifst` is moved
!> to row `ilst`, by an orthogonal/unitary similarity transformation.
!>
!> `t` is the Schur form (upper quasi-triangular for real types, upper
!> triangular for complex) and is updated in place. `ifst` and `ilst` are
!> 1-based indices (inout): on exit they may be adjusted to point to the
!> first row of the affected block (real 2x2 blocks).
!>
!> If `q` is present it is updated with the Schur vectors (`compq='V'`);
!> otherwise the vectors are not updated (`compq='N'`). `q` may be passed
!> without `compq` to request updating.
!>
!> `info` follows the LAPACK convention (negative: invalid argument; for
!> real types `info == 1` means two adjacent blocks were too close to
!> swap); MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_ctrexc(t, ifst, ilst, q, compq, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: t(:,:)
    integer, intent(inout) :: ifst
    integer, intent(inout) :: ilst
    complex(REAL32), intent(inout), optional, target :: q(:,:)
    character, intent(in), optional :: compq
    character :: local_compq
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldt, ldq, allocation_status
    complex(REAL32), target :: l_q(1,1)
    complex(REAL32), pointer :: local_q(:,:)
    local_q => null()
    n = size(t,2)
    ldt = max(1,size(t,1))
    if (size(t,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(q)) then
        if (size(q,1) < n .or. size(q,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_q => q
        ldq = max(1,size(q,1))
    else
        local_q => l_q
        ldq = 1
    end if
    if (present(compq)) then
        local_compq = compq
    else if (present(q)) then
        local_compq = 'V'
    else
        local_compq = 'N'
    end if
    if (index('VvNn', local_compq) == 0) then
        local_info = -1001
        goto 404
    end if
    if ((local_compq == 'V' .or. local_compq == 'v') .and. .not. present(q)) then
        local_info = -1001
        goto 404
    end if
    allocation_status = 0
    if (allocation_status == 0) then
        call f77_trexc(local_compq, n, t, ldt, local_q, ldq, ifst, ilst, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trexc', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trexc:f77_trexc]].
!> See also: [[mfi_trexc]], [[f77_trexc]].
!> Reorders the Schur factorization \( A = Q T Q^H \) so that the diagonal
!> block (real) or element (complex) of `t` with row index `ifst` is moved
!> to row `ilst`, by an orthogonal/unitary similarity transformation.
!>
!> `t` is the Schur form (upper quasi-triangular for real types, upper
!> triangular for complex) and is updated in place. `ifst` and `ilst` are
!> 1-based indices (inout): on exit they may be adjusted to point to the
!> first row of the affected block (real 2x2 blocks).
!>
!> If `q` is present it is updated with the Schur vectors (`compq='V'`);
!> otherwise the vectors are not updated (`compq='N'`). `q` may be passed
!> without `compq` to request updating.
!>
!> `info` follows the LAPACK convention (negative: invalid argument; for
!> real types `info == 1` means two adjacent blocks were too close to
!> swap); MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_ztrexc(t, ifst, ilst, q, compq, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: t(:,:)
    integer, intent(inout) :: ifst
    integer, intent(inout) :: ilst
    complex(REAL64), intent(inout), optional, target :: q(:,:)
    character, intent(in), optional :: compq
    character :: local_compq
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldt, ldq, allocation_status
    complex(REAL64), target :: l_q(1,1)
    complex(REAL64), pointer :: local_q(:,:)
    local_q => null()
    n = size(t,2)
    ldt = max(1,size(t,1))
    if (size(t,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(q)) then
        if (size(q,1) < n .or. size(q,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_q => q
        ldq = max(1,size(q,1))
    else
        local_q => l_q
        ldq = 1
    end if
    if (present(compq)) then
        local_compq = compq
    else if (present(q)) then
        local_compq = 'V'
    else
        local_compq = 'N'
    end if
    if (index('VvNn', local_compq) == 0) then
        local_info = -1001
        goto 404
    end if
    if ((local_compq == 'V' .or. local_compq == 'v') .and. .not. present(q)) then
        local_info = -1001
        goto 404
    end if
    allocation_status = 0
    if (allocation_status == 0) then
        call f77_trexc(local_compq, n, t, ldt, local_q, ldq, ifst, ilst, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trexc', local_info)
    end if
end subroutine
end module

