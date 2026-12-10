#ifndef CRPROPA_REFERENCED_H
#define CRPROPA_REFERENCED_H

#include <cstddef>
#include <type_traits>

#ifdef DEBUG
#include <iostream>
#include <typeinfo>
#endif

namespace crpropa {
/**
 * \addtogroup Core
 * @{
 */

/**
 @class Referenced
 @brief Base class for reference counting

 A form of memory management is needed to prevent memory leaks when using MPC in Python via SWIG.
 This base class enables reference counting.
 Every reference increases the reference counter, every dereference decreases it.
 When the counter is decreased to 0, the object is deleted.
 Candidate, Module, MagneticField and Source inherit from this class
 */
class Referenced {
	public:

	constexpr Referenced() noexcept :
		_referenceCount(0) {
	}

	constexpr Referenced(const Referenced&) noexcept :
		_referenceCount(0) {
	}

	constexpr Referenced& operator =(const Referenced&) noexcept {
		return *this;
	}

	size_t addReference() const noexcept {
		int newRef;
		#if defined(OPENMP_3_1)
			#pragma omp atomic capture
			{newRef = _referenceCount++;}
		#elif defined(__GNUC__)
			newRef = __sync_add_and_fetch(&_referenceCount, 1);
		#else
			#pragma omp critical(newRef)
			{newRef = _referenceCount++;}
		#endif
		return newRef;
	}

	#ifdef DEBUG
	size_t removeReference() const noexcept {
		if (_referenceCount == 0)
			std::cerr
				<< "WARNING: Remove reference from Object with NO references: "
				<< typeid(*this).name() << std::endl;
	#else
	size_t removeReference() const noexcept {
	#endif
		int newRef;
		#if defined(OPENMP_3_1)
			#pragma omp atomic capture
			{newRef = _referenceCount--;}
		#elif defined(__GNUC__)
			newRef = __sync_sub_and_fetch(&_referenceCount, 1);
		#else
			#pragma omp critical(newRef)
			{newRef = _referenceCount--;}
		#endif

		if (newRef == 0) {
			delete this;
		}
		return newRef;
	}

	constexpr int removeReferenceNoDelete() const noexcept {
		return --_referenceCount;
	}

	constexpr size_t getReferenceCount() const noexcept {
		return _referenceCount;
	}

	virtual ~Referenced() noexcept {
		#ifdef DEBUG
		if (_referenceCount)
			std::cerr << "WARNING: Deleting Object with references: "
					<< typeid(*this).name() << std::endl;
		#endif
	}

	protected:

	mutable size_t _referenceCount;
};

inline void intrusive_ptr_add_ref(Referenced* p) noexcept {
	p->addReference();
}
inline void intrusive_ptr_release(Referenced* p) noexcept {
	p->removeReference();
}


// helper Reference class functions, which function to use is decided at compile time!
template<class T>
typename std::enable_if_t<std::is_base_of<Referenced, T>::value>
inline addReferenceIf(T* ptr) noexcept {
	if (ptr) ptr->addReference();
}
template<class T>
typename std::enable_if_t<!std::is_base_of<Referenced, T>::value>
inline addReferenceIf(T* ptr) noexcept {}

template<class T>
typename std::enable_if_t<std::is_base_of<Referenced, T>::value>
inline removeReferenceIf(T* ptr, bool noDelete) noexcept {
	if (ptr && !noDelete) ptr->removeReference();
	else if (ptr && noDelete) ptr->removeReferenceNoDelete();
}
template<class T>
typename std::enable_if_t<!std::is_base_of<Referenced, T>::value>
inline removeReferenceIf(T* ptr, bool noDelete) noexcept {}

/**
 @class ref_ptr
 @brief Referenced pointer

 This class manages the memory of objects that inherit the class Referenced.
 Every other object is not managed but instead treated as raw pointer and should
 be managed by the original variable owner.
 */
template<class T>
class ref_ptr {
public:
	typedef T element_type;

	/** Default Constructor */
	constexpr ref_ptr() noexcept : _ptr(0), _noDelete(false) {}
	#ifndef SWIG 
	/** Constructor from reference
	 * Use this constructor if you want to use a stack pointer,
	 * so every pointer not created with a new operator.
	 */
	explicit ref_ptr(T &ref) noexcept : _ptr(&ref), _noDelete(true) {
		addReferenceIf(_ptr); // still add/remove reference, just not delete at the end
	}
	#endif
	/** Constructor from pointer
	 * Should not be used with stack pointer,
	 * so every pointer not created with a new operator.
	 */
	ref_ptr(T* ptr, bool noDelete=false) noexcept : _ptr(ptr), _noDelete(noDelete) {
		addReferenceIf(_ptr);
	}
	/** Constructor from ref_ptr with same template type */
	ref_ptr(const ref_ptr& rp) noexcept : _ptr(rp._ptr), _noDelete(rp._noDelete) {
		addReferenceIf(_ptr);
	}
	/** Constructor from ref_ptr with other template type, must be convertable */
	template<class Other> 
	ref_ptr(const ref_ptr<Other>& rp) noexcept : _ptr(rp._ptr), _noDelete(rp._noDelete) {
		addReferenceIf(_ptr);
	}

	/** destructor */
	~ref_ptr() noexcept {
		removeReferenceIf(_ptr, _noDelete);
		_ptr = 0;
	}

	/** Assign operator for ref_ptr with same template type */
	ref_ptr& operator =(const ref_ptr& rp) noexcept {
		assign(rp);
		return *this;
	}
	/** Assign operator for ref_ptr with other template type, must be convertable */
	template<class Other> 
	ref_ptr& operator =(const ref_ptr<Other>& rp) noexcept {
		assign(rp);
		return *this;
	}
	/** Assign operator for pointer, do not assign stack pointer */
	ref_ptr& operator =(T* ptr) noexcept {
		if (_ptr != ptr) {
			T* tmp_ptr = _ptr;
			_ptr = ptr;
			addReferenceIf(_ptr);
			removeReferenceIf(tmp_ptr, _noDelete);
			_noDelete = false;
		}
		return *this;
	}

	constexpr operator T*() const noexcept {
		return _ptr;
	}

	constexpr T& operator*() const noexcept {
		return *_ptr;
	}
	constexpr T* operator->() const noexcept {
		return _ptr;
	}
	constexpr T* get() const noexcept {
		return _ptr;
	}

	constexpr bool operator!() const noexcept {
		return _ptr == 0;
	}

	constexpr bool valid() const noexcept {
		return _ptr != 0;
	}

	T* release() noexcept {
		T* tmp = _ptr;
		removeReferenceIf(_ptr, true);
		// reset to defaults:
		_ptr = 0;
		_noDelete = false;
		return tmp;
	}

	void swap(ref_ptr& rp) noexcept {
		T* tmp = _ptr;
		_ptr = rp._ptr;
		rp._ptr = tmp;
		bool noDeleteTmp = _noDelete;
		_noDelete = rp._noDelete;
		rp._noDelete = noDeleteTmp;
	}

private:

	template<class Other> 
	void assign(const ref_ptr<Other>& rp) noexcept {
		if (_ptr != rp._ptr) {
			T* tmp_ptr = _ptr;
			_ptr = rp._ptr;
			addReferenceIf(_ptr);
			removeReferenceIf(tmp_ptr, _noDelete);
			_noDelete = rp._noDelete;
		}
	}

	template<class Other> friend class ref_ptr;

	T* _ptr;
	bool _noDelete = false;
};

template<class T>
inline void swap(ref_ptr<T>& rp1, ref_ptr<T>& rp2) noexcept {
	rp1.swap(rp2);
}

template<class T> 
inline constexpr T* get_pointer(const ref_ptr<T>& rp) noexcept {
	return rp.get();
}

template<class T, class Y> 
inline ref_ptr<T> static_pointer_cast(const ref_ptr<Y>& rp) {
	return static_cast<T*>(rp.get());
}

template<class T, class Y> 
inline ref_ptr<T> dynamic_pointer_cast(const ref_ptr<Y>& rp) {
	return dynamic_cast<T*>(rp.get());
}

template<class T, class Y> 
inline ref_ptr<T> const_pointer_cast(const ref_ptr<Y>& rp) {
	return const_cast<T*>(rp.get());
}

/** @}*/
} // namespace crpropa

#endif // CRPROPA_REFERENCED_H
