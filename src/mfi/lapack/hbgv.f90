module mfi_lapack_hbgv
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for HBGV.
!> Supports c, z.
!> See also:
!> [[f77_hbgv:chbgv]], [[f77_hbgv:zhbgv]].
interface mfi_hbgv
    module procedure :: mfi_chbgv
    module procedure :: mfi_zhbgv
end interface

contains

!> Modern interface for [[f77_hbgv:f77_hbgv]].
!> See also: [[mfi_hbgv]], [[f77_hbgv]].
!> Solves the generalized symmetric/Hermitian-definite banded eigenproblem
!> \( A x = \lambda B x \), returning all eigenvalues in `w` and, when `z`
!> is present, the eigenvectors.
!>
!> `ab` holds `A` in band storage `(ka+1, n)` and `bb` holds the positive
!> definite `B` in band storage `(kb+1, n)`; both are overwritten. `ka`
!> defaults to `size(ab,1)-1` and `kb` to `size(bb,1)-1`. `uplo` selects
!> the stored triangle (`'U'` by default); `z` must be at least `n x n`.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_chbgv(ab, bb, w, ka, kb, uplo, z, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ab(:,:)
    complex(REAL32), intent(inout) :: bb(:,:)
    real(REAL32), intent(out) :: w(:)
    integer,     intent(in),  optional :: ka, kb
    character, intent(in), optional :: uplo
    character :: local_uplo
    complex(REAL32), intent(out), optional :: z(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobz
    integer :: n, lka, lkb, ldab, ldbb, ldz, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    work => null()
    rwork => null()
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    ldbb = max(1,size(bb,1))
    lka = size(ab,1) - 1
    if (present(ka)) lka = ka
    lkb = size(bb,1) - 1
    if (present(kb)) lkb = kb
    allocation_status = 0
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. lka < 0 .or. lkb < 0 .or. lkb > lka .or. &
        size(ab,1) < lka+1 .or. size(bb,1) < lkb+1) then
        local_info = -1001
        goto 404
    end if
    if (size(bb,2) < n .or. size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if (n > 0 .and. (size(z,1) < n .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        jobz = 'V'
        ldz = max(1, size(z,1))
    else
        jobz = 'N'
        ldz = 1
    end if
    allocate(work(max(1,5*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(max(1,5*n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    if (present(z)) then
        call f77_hbgv(jobz, local_uplo, n, lka, lkb, ab, ldab, bb, ldbb, w, z, &
                          ldz, work, rwork, local_info)
    else
        block
            complex(REAL32) :: z_dummy(1,1)
            z_dummy = 0.0_wp
            call f77_hbgv(jobz, local_uplo, n, lka, lkb, ab, ldab, bb, ldbb, w, &
                              z_dummy, ldz, work, rwork, local_info)
        end block
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hbgv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hbgv:f77_hbgv]].
!> See also: [[mfi_hbgv]], [[f77_hbgv]].
!> Solves the generalized symmetric/Hermitian-definite banded eigenproblem
!> \( A x = \lambda B x \), returning all eigenvalues in `w` and, when `z`
!> is present, the eigenvectors.
!>
!> `ab` holds `A` in band storage `(ka+1, n)` and `bb` holds the positive
!> definite `B` in band storage `(kb+1, n)`; both are overwritten. `ka`
!> defaults to `size(ab,1)-1` and `kb` to `size(bb,1)-1`. `uplo` selects
!> the stored triangle (`'U'` by default); `z` must be at least `n x n`.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zhbgv(ab, bb, w, ka, kb, uplo, z, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ab(:,:)
    complex(REAL64), intent(inout) :: bb(:,:)
    real(REAL64), intent(out) :: w(:)
    integer,     intent(in),  optional :: ka, kb
    character, intent(in), optional :: uplo
    character :: local_uplo
    complex(REAL64), intent(out), optional :: z(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobz
    integer :: n, lka, lkb, ldab, ldbb, ldz, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    work => null()
    rwork => null()
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    ldbb = max(1,size(bb,1))
    lka = size(ab,1) - 1
    if (present(ka)) lka = ka
    lkb = size(bb,1) - 1
    if (present(kb)) lkb = kb
    allocation_status = 0
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. lka < 0 .or. lkb < 0 .or. lkb > lka .or. &
        size(ab,1) < lka+1 .or. size(bb,1) < lkb+1) then
        local_info = -1001
        goto 404
    end if
    if (size(bb,2) < n .or. size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if (n > 0 .and. (size(z,1) < n .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        jobz = 'V'
        ldz = max(1, size(z,1))
    else
        jobz = 'N'
        ldz = 1
    end if
    allocate(work(max(1,5*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(max(1,5*n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    if (present(z)) then
        call f77_hbgv(jobz, local_uplo, n, lka, lkb, ab, ldab, bb, ldbb, w, z, &
                          ldz, work, rwork, local_info)
    else
        block
            complex(REAL64) :: z_dummy(1,1)
            z_dummy = 0.0_wp
            call f77_hbgv(jobz, local_uplo, n, lka, lkb, ab, ldab, bb, ldbb, w, &
                              z_dummy, ldz, work, rwork, local_info)
        end block
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hbgv', local_info)
    end if
end subroutine
end module

