! Path helpers and filesystem operations. The operations call
! semba::utils (src_cpp/utils/filesystem.cpp), which uses std::filesystem.
module directoryUtils_m
   use FDETYPES_m
   use iso_c_binding, only: c_char, c_int, c_size_t
   implicit none
   private

   public :: add_extension
   public :: create_folder
   public :: remove_extension
   public :: folder_exists
   public :: join_path
   public :: get_last_component
   public :: remove_folder
   public :: file_exists
   public :: file_has_samples
   public :: delete_file
   public :: list_files
   public :: create_file_with_path
   public :: atomic_replace_file
   public :: set_aside_previous_files
   public :: get_path_separator

   interface
      integer(c_int) function semba_fs_is_directory(path, pathLength) bind(c, name="semba_fs_is_directory")
         import :: c_char, c_int, c_size_t
         character(kind=c_char), intent(in) :: path(*)
         integer(c_size_t), value :: pathLength
      end function semba_fs_is_directory

      integer(c_int) function semba_fs_create_directories(path, pathLength) &
         bind(c, name="semba_fs_create_directories")
         import :: c_char, c_int, c_size_t
         character(kind=c_char), intent(in) :: path(*)
         integer(c_size_t), value :: pathLength
      end function semba_fs_create_directories

      integer(c_int) function semba_fs_remove_tree(path, pathLength) bind(c, name="semba_fs_remove_tree")
         import :: c_char, c_int, c_size_t
         character(kind=c_char), intent(in) :: path(*)
         integer(c_size_t), value :: pathLength
      end function semba_fs_remove_tree

      integer(c_int) function semba_fs_remove_file(path, pathLength) bind(c, name="semba_fs_remove_file")
         import :: c_char, c_int, c_size_t
         character(kind=c_char), intent(in) :: path(*)
         integer(c_size_t), value :: pathLength
      end function semba_fs_remove_file

      integer(c_int) function semba_fs_replace_file(source, sourceLength, targetPath, targetLength) &
         bind(c, name="semba_fs_replace_file")
         import :: c_char, c_int, c_size_t
         character(kind=c_char), intent(in) :: source(*), targetPath(*)
         integer(c_size_t), value :: sourceLength, targetLength
      end function semba_fs_replace_file
   end interface

contains

   !------------------------------------------------------------
   ! Add an extension to a filename
   !------------------------------------------------------------
   function add_extension(filename, ext) result(fullname)
      character(len=*), intent(in) :: filename, ext
      character(len=:), allocatable :: fullname

      fullname = trim(filename)//trim(ext)
   end function add_extension

   !------------------------------------------------------------
   ! Check if a folder exists
   !------------------------------------------------------------
   function folder_exists(path) result(exists)
      character(len=*), intent(in) :: path
      logical :: exists

      exists = semba_fs_is_directory(path, len_trim(path, c_size_t)) /= 0
   end function folder_exists

   !------------------------------------------------------------
   ! Remove the final extension from a filename
   !------------------------------------------------------------
   function remove_extension(filename) result(base)
      character(len=*), intent(in) :: filename
      character(len=BUFSIZE) :: base
      integer :: last_dot, n, i

      base = trim(filename)
      n = len_trim(base)
      last_dot = 0

      do i = n, 1, -1
         if (base(i:i) == '.') then
            last_dot = i
            exit
         end if
      end do

      if (last_dot > 0) then
         base = base(:last_dot - 1)
      end if
   end function remove_extension

   !------------------------------------------------------------
   ! Join two path components into one (simplified)
   !------------------------------------------------------------
   function join_path(base, child) result(fullpath)
      character(len=*), intent(in) :: base, child
      character(len=:), allocatable :: fullpath
      character(len=1) :: sep
      integer :: n

      sep = get_path_separator()

      fullpath = trim(base)
      n = len_trim(fullpath)

      if (n > 0) then
         if (fullpath(n:n) /= sep) fullpath = fullpath//sep
      end if

      fullpath = fullpath//trim(child)
   end function join_path

   !------------------------------------------------------------
   ! Get the last component of a path (file or folder)
   !------------------------------------------------------------
   function get_last_component(path) result(component)
      character(len=*), intent(in) :: path
      character(len=BUFSIZE) :: component
      integer :: last_slash, n

      n = len_trim(path)
      component = path(:n)

      if (n > 0) then
         if (component(n:n) == get_path_separator()) component = component(:n - 1)
      end if

      last_slash = scan(component, get_path_separator(), .TRUE.)

      if (last_slash > 0) then
         component = component(last_slash + 1:)
      end if
   end function get_last_component

   !------------------------------------------------------------
   ! Create a folder (portable)
   !------------------------------------------------------------
   subroutine create_folder(path, ios)
      character(len=*), intent(in) :: path
      integer, intent(out) :: ios

      if (folder_exists(path)) then
         ios = 0
         return
      end if

      ios = semba_fs_create_directories(path, len_trim(path, c_size_t))
   end subroutine create_folder

   !------------------------------------------------------------
   ! Remove a folder
   !------------------------------------------------------------
   subroutine remove_folder(path, ios)
      character(len=*), intent(in) :: path
      integer, intent(out) :: ios

      if (.not. folder_exists(path)) then
         ios = 0
         return
      end if

      ios = semba_fs_remove_tree(path, len_trim(path, c_size_t))

   end subroutine remove_folder

   !------------------------------------------------------------
   ! Check if a file exists
   !------------------------------------------------------------
   function file_exists(path) result(exists)
      character(len=*), intent(in) :: path
      logical :: exists

      inquire (file=trim(path), exist=exists)
   end function file_exists

   !------------------------------------------------------------
   ! Check whether a file holds at least minimumSamples lines
   ! that can be read as a (time, value) pair. Missing, unreadable
   ! and empty files all return false.
   !------------------------------------------------------------
   function file_has_samples(fileName, minimumSamples) result(hasSamples)
      character(len=*), intent(in) :: fileName
      integer, intent(in), optional :: minimumSamples
      logical :: hasSamples
      integer :: unit, ios, countValue, required
      real(kind=RKIND) :: sampleTime, sampleValue

      required = 1
      if (present(minimumSamples)) required = max(1, minimumSamples)
      hasSamples = .false.

      open (newunit=unit, file=trim(adjustl(fileName)), status='old', action='read', iostat=ios)
      if (ios /= 0) return

      countValue = 0
      do
         read (unit, *, iostat=ios) sampleTime, sampleValue
         if (ios /= 0) exit
         countValue = countValue + 1
         if (countValue >= required) exit
      end do
      close (unit)

      hasSamples = countValue >= required
   end function file_has_samples

   !------------------------------------------------------------
   ! Delete a file
   !------------------------------------------------------------
   subroutine delete_file(path, ios)
      character(len=*), intent(in) :: path
      integer, intent(out) :: ios

      if (.not. file_exists(path)) then
         ios = 0
         return
      end if

      ios = semba_fs_remove_file(path, len_trim(path, c_size_t))

   end subroutine delete_file

   !------------------------------------------------------------
   ! List files in a folder (simple)
   !------------------------------------------------------------
   subroutine list_files(path, files, nfiles, ios)
      character(len=*), intent(in) :: path
      character(len=BUFSIZE), dimension(:), intent(out) :: files
      integer, intent(out) :: nfiles
      integer, intent(out) :: ios

      character(len=BUFSIZE) :: cmd
      character(len=BUFSIZE) :: line
      integer :: i
      integer :: unit

      nfiles = 0
      ios = 0

      if (.not. folder_exists(path)) then
         ios = 1
         return
      end if

#ifdef __WIN32__
      cmd = 'dir /B "'//trim(path)//'"'
#else
      cmd = 'ls -1 "'//trim(path)//'"'
#endif

      open (newunit=unit, file=cmd, action='read', status='old', iostat=ios)

      if (ios /= 0) return

      do
         read (unit, '(A)', iostat=ios) line
         if (ios /= 0) exit
         i = i + 1
         if (i > size(files)) then
            ios = 2
            exit
         end if
         files(i) = adjustl(trim(line))
      end do

      nfiles = i
      close (unit)

   end subroutine list_files

   !------------------------------------------------------------
   ! Create a file, creating its folder if needed
   !------------------------------------------------------------
   subroutine create_file_with_path(fullpath, ios)
      character(len=*), intent(in) :: fullpath
      integer, intent(out) :: ios
      integer :: unit

      character(len=BUFSIZE) :: folder
      integer :: pos

      ios = 0
      ! Find last slash or backslash
      pos = scan(trim(fullpath), '/\\', BACK=.true.)

      if (pos > 0) then
         folder = adjustl(fullpath(:pos - 1))
         call create_folder(trim(folder), ios)
         if (ios /= 0) return
      end if
      open (newunit=unit, file=trim(adjustl(fullpath)), status='replace', iostat=ios)
      if (ios == 0) close (unit)

   end subroutine create_file_with_path

   ! Moves the files of folder that exist into folder/before_resume_<k>, with k the first unused number,
   ! so that a resumed run does not overwrite what the previous run wrote. aside_folder is empty when
   ! none of them existed.
   subroutine set_aside_previous_files(folder, file_names, aside_folder, ios)
      character(len=*), intent(in) :: folder, file_names(:)
      character(len=*), intent(out) :: aside_folder
      integer, intent(out) :: ios
      character(len=BUFSIZE) :: source, destination
      character(len=16) :: number
      integer :: i, k
      logical :: any_existing

      aside_folder = ''
      ios = 0
      any_existing = .false.
      do i = 1, size(file_names)
         source = join_path(folder, file_names(i))
         if (file_exists(source)) any_existing = .true.
      end do
      if (.not. any_existing) return
      k = 1
      do
         write (number, '(i0)') k
         destination = join_path(folder, 'before_resume_'//trim(number))
         if (.not. folder_exists(destination)) exit
         k = k + 1
      end do
      call create_folder(destination, ios)
      if (ios /= 0) return
      aside_folder = destination
      do i = 1, size(file_names)
         source = join_path(folder, file_names(i))
         if (.not. file_exists(source)) cycle
         destination = join_path(aside_folder, file_names(i))
         call atomic_replace_file(source, destination, ios)
         if (ios /= 0) return
      end do
   end subroutine set_aside_previous_files

   ! Renames source to targetValue, replacing targetValue if it exists.
   subroutine atomic_replace_file(source, targetValue, ios)
      character(len=*), intent(in) :: source, targetValue
      integer, intent(out) :: ios

      ios = semba_fs_replace_file(source, len_trim(source, c_size_t), targetValue, len_trim(targetValue, c_size_t))
   end subroutine atomic_replace_file

   function get_path_separator() result(sep)
      character(len=1) :: sep

#ifdef __WIN32__
      sep = '\'
#else
      sep = '/'
#endif

   end function get_path_separator

end module directoryUtils_m
