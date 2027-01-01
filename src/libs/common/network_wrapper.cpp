/**
 * @file network_wrapper.cpp
 * @brief Implementation of network_wrapper.
 */
#include "network_wrapper.h"
#include "network_package.h"
#include "utilities.h"
#include "system_variables.h"
#include <iostream>
#include <fstream>
#include <vector>
#include <cstring>
#include <sstream>
#include <thread>

#ifdef OS_WIN
#include <Windows.h>
#include <conio.h>
#endif


#ifdef OS_LINUX
#include <arpa/inet.h>
#include <unistd.h>
#include <sys/types.h>
#include <sys/select.h>
#include<sys/wait.h>
#include <errno.h>
#include <signal.h>
#endif

using namespace std;

/**
 * @brief W get hostname.
 *
 * @return Description.
 */
string w_get_hostname()
{
	char* temp;
	string hostname("");
#ifdef OS_WIN
	temp = getenv("COMPUTERNAME");
	hostname = temp;
	temp = 0;

#else
	temp = getenv("HOSTNAME");
	if (temp != 0) {
		hostname = temp;
		temp = 0;
}
	else {
		temp = new char[512];
		if (gethostname(temp, 512) == 0) { // success = 0, failure = -1
			hostname = temp;
		}
		delete[]temp;
		temp = 0;
	}

#endif
	return hostname;

}

/**
 * @brief W init.
 *
 * @return Description.
 */
string w_init()
{
	stringstream ss;
#ifdef OS_WIN
	WSADATA wsaData;
	if (WSAStartup(MAKEWORD(2,0),  &wsaData)!=0)
	{
		ss << "WSAStartup failed " << w_get_error_msg() << endl;
	}
#endif
	return ss.str();
}

/**
 * @brief W close.
 *
 * @param sockfd Description.
 *
 * @return Description.
 */
int w_close(int sockfd)
{
  int n;
	#ifdef OS_WIN
	shutdown(sockfd, SD_BOTH);
	if ((n = closesocket(sockfd)) != 0)
	{
		//cerr << "error closing socket: "  << w_get_error_msg() << endl;
	}
	return n;
	#endif
	#ifdef OS_LINUX
    n = shutdown(sockfd, 2);
	n = close(sockfd);
	#endif
	return n;
}

/**
 * @brief W cleanup.
 */
void w_cleanup()
{
   #ifdef OS_WIN
	WSACleanup();
   #endif
}


std::pair<int,std::string> w_getaddrinfo(const char *node, const char *service,
			  const struct addrinfo *hints, struct addrinfo **res)
{
	int status;
	stringstream ss;
	if ((status = getaddrinfo(node, service, hints, res)) !=0)
	{
		ss << "getaddrinfo error: " << gai_strerror(status) << endl;
	}
	return std::pair<int,string> (status,ss.str());
}

/**
 * @brief W getnameinfo vec.
 *
 * @param sockfd Description.
 * @param flags Description.
 *
 * @return Description.
 */
vector<string> w_getnameinfo_vec(int sockfd, int flags)
{
	char host[INET6_ADDRSTRLEN];
	char port[INET6_ADDRSTRLEN];
	struct sockaddr_storage addr;
	socklen_t addr_len = sizeof addr;

	// both calls below can fail, and when they do they leave host and port alone. these used
	// to be read no matter what, which handed back whatever bytes were already sitting in this
	// scratch space - that junk then got stored as a machine name, counted against that
	// machine, and passed out through the api, where it is not even readable as text.
	host[0] = '\0';
	port[0] = '\0';

	if (getpeername(sockfd, (struct sockaddr*) &addr, &addr_len) == 0)
	{
		if (getnameinfo((struct sockaddr*) &addr, addr_len, host, sizeof host,
			port, sizeof port, flags) != 0)
		{
			// there is an address but no name for it - the lookup failed or timed out, which
			// is normal for a private address on a machine with no reverse dns for it. the
			// numeric address is a fine label and is always available.
			host[0] = '\0';
			port[0] = '\0';
			if (getnameinfo((struct sockaddr*) &addr, addr_len, host, sizeof host,
				port, sizeof port, NI_NUMERICHOST | NI_NUMERICSERV) != 0)
			{
				host[0] = '\0';
				port[0] = '\0';
			}
		}
	}

	vector<string> name_info;
	// last resort, when there is not even an address to work with. tied to the socket so that
	// two agents in this state stay separate: sharing one name would add their failures
	// together as if they came from one machine, and could quarantine a machine that was fine.
	name_info.push_back(host[0] != '\0' ? string(host) : "unknown-host-" + to_string(sockfd));
	name_info.push_back(port[0] != '\0' ? string(port) : "unknown-port");
	return name_info;
}

/**
 * @brief W getnameinfo string.
 *
 * @param sockfd Description.
 * @param flags Description.
 *
 * @return Description.
 */
string w_getnameinfo_string(int sockfd, int flags)
{
	vector<string> name_info_vec = w_getnameinfo_vec(sockfd, flags);
	stringstream ss;
	ss << name_info_vec[0] << ":" << name_info_vec[1];
	return ss.str();
}

/**
 * @brief W socket.
 *
 * @param domain Description.
 * @param type Description.
 * @param protocol Description.
 *
 * @return Description.
 */
int w_socket(int domain, int type, int protocol)
{
	int sockfd = socket(domain, type, protocol);
	if (sockfd < 0) {
		//cerr << "socket error: "  << w_get_error_msg() << endl;
	}
#ifdef OS_LINUX
//    int one = 1;
//    int retval = setsockopt(sockfd,SOL_SOCKET,SO_NOSIGPIPE,&one,sizeof(one));
//    if (retval != 0)
//    {
//        cout << "WARNING: unable to set SO_NOSIGPIPE on socket, continuing..." << endl;
//    }
    signal(SIGPIPE, SIG_IGN);

#endif
	return sockfd;
}

/**
 * @brief W connect.
 *
 * @param sockfd Description.
 * @param serv_addr Description.
 * @param addrlen Description.
 *
 * @return Description.
 */
int w_connect(int sockfd, struct sockaddr *serv_addr, socklen_t addrlen)
{
	int n=0;
	if ((n=connect(sockfd, serv_addr, addrlen)) == -1 )
	{
		//cerr << "connect error: " << w_get_error_msg() << endl;
	}
	return n;
}

/**
 * @brief W bind.
 *
 * @param sockfd Description.
 * @param my_addr Description.
 * @param addrlen Description.
 *
 * @return Description.
 */
int w_bind(int sockfd, struct sockaddr *my_addr, socklen_t addrlen)
{
	int n=0;
	if ((n=::bind(sockfd, my_addr, addrlen)) == -1 )
	{

		//cerr << "bind error: " << w_get_error_msg() << endl;
	}
	return n;
}

/**
 * @brief W accept.
 *
 * @param sockfd Description.
 * @param addr Description.
 * @param addrlen Description.
 *
 * @return Description.
 */
int w_accept(int sockfd, struct sockaddr *addr, socklen_t *addrlen)
{
	int n=0;
	if ((n=accept(sockfd, addr, addrlen)) == -1)
	{
		//cerr << "bind error: " << w_get_error_msg() << endl;
	}
	return n;
}


/**
 * @brief W listen.
 *
 * @param sockfd Description.
 * @param backlog Description.
 *
 * @return Description.
 */
int w_listen(int sockfd, int backlog)
{
	int n;
	if ((n = listen(sockfd, backlog)) == -1)
	{
		//cerr << "listen error: "  << w_get_error_msg() << endl;
	}
	return n;
}

/**
 * @brief W recv.
 *
 * @param sockfd Description.
 * @param buf Description.
 * @param len Description.
 * @param flags Description.
 *
 * @return Description.
 */
int w_recv(int sockfd, int8_t *buf, int64_t len, int flags)
{
	int n;
	n = recv(sockfd, (char*)buf, len, flags);
	if (n < 0){
		//cerr << "recv error: "  << w_get_error_msg() << endl;
	}
	return n;
}
/**
 * @brief W send.
 *
 * @param sockfd Description.
 * @param buf Description.
 * @param len Description.
 * @param flags Description.
 *
 * @return Description.
 */
int w_send(int sockfd, int8_t *buf, int64_t len, int flags)
{
	int n;
	n = send(sockfd, (char*)buf, len, flags);
	if (n < 0){
		//cerr << "send error: "  << w_get_error_msg() << endl;
	}
	return n;
}

/**
 * @brief W sendall.
 *
 * @param sockfd Description.
 * @param buf Description.
 * @param len Description.
 *
 * @return Description.
 */
int w_sendall(int sockfd, int8_t *buf, int64_t *len)
{
	unsigned long total = 0; // how many bytes we've sent
	unsigned long bytesleft = *len; // how many we have left to send
	// 1 = success, because that is the honest answer for a zero-length send: nothing was asked
	// for and nothing failed. it matters that this is not 0 - callers read 0 as "the other end
	// closed the connection" and would drop a working agent.
	//
	// left uninitialised, a *len of 0 skips the loop and returns whatever was on the stack,
	// which the caller then reads as failure, closed or success at random. no current caller
	// passes 0 - NetPackage::recv guards with `if (data_len > 0)` - so this never fired, but
	// nothing stops the next one.
	int n = 1;
	while(total < *len) {
		n = send(sockfd, (char*)buf + total, bytesleft, 0);
		if (n == -1) { break; }  //error
		if (n == 0) { break; } //connection closed
		total += n;
		bytesleft -= n;
	}
	*len = total; // return number actually sent here
		if (n < 0){
		//cerr << "w_sendall error: " << n << endl;
	}
	if (n > 0) {n = 1;}
	return n; // return -1 on failure, 0 closed connection or 1 on success
}


/**
 * @brief W recvall.
 *
 * @param sockfd Description.
 * @param buf Description.
 * @param len Description.
 *
 * @return Description.
 */
int w_recvall(int sockfd, int8_t *buf, int64_t *len)
{
	unsigned long total = 0; // how many bytes we've received
	unsigned long bytesleft = *len; // how many we have left to receive
	// same as w_sendall above: 1 so a zero-length receive reports success rather than returning
	// a stack value that reads as a closed connection or an error
	int n = 1;
	while(total < *len) {
		n = recv(sockfd, (char*)buf + total, bytesleft, 0);
		if (n == -1) { break; }  //error
		if (n == 0) { break; } //connection closed
		total += n;
		bytesleft -= n;
	}
	*len = total; // return number actually received here
	if (n < 0){n = -1;}
	else if (n > 0) {n = 1;}
	return n; // return -1 on failure, 0 closed connection or 1 on success
}

/**
 * @brief W bind first avl.
 *
 * @param servinfo Description.
 * @param sockfd Description.
 *
 * @return Description.
 */
addrinfo* w_bind_first_avl(addrinfo *servinfo, int &sockfd)
{
	// loop through all the results and bind to the first we can
	struct addrinfo *p;
	int yes = 1;
	for(p = servinfo; p != nullptr; p = p->ai_next)
	{
		if ((sockfd = w_socket(p->ai_family, p->ai_socktype,
		p->ai_protocol)) == -1)
		{
			continue;
		}
		if (setsockopt(sockfd, SOL_SOCKET, SO_REUSEADDR, (const char*)&yes,
		sizeof(yes)) == -1)
		{
			return nullptr;
		}
		if (w_bind(sockfd, p->ai_addr, p->ai_addrlen) == -1)
		{
			w_close(sockfd);
			continue;
		}
	break;
	}
	if (p == nullptr) {
		//cerr << "server: failed to bind" << endl;
	}
	return p;
}

/**
 * @brief W connect first avl.
 *
 * @param servinfo Description.
 * @param sockfd Description.
 *
 * @return Description.
 */
addrinfo* w_connect_first_avl(addrinfo *servinfo, int &sockfd)
{
	// loop through all the results and connect to the first we can
	struct addrinfo *p;
	for(p = servinfo; p != nullptr; p = p->ai_next)
	{
		if ((sockfd = w_socket(p->ai_family, p->ai_socktype,
		p->ai_protocol)) == -1)
		{
			continue;
		}
		if (w_connect(sockfd, p->ai_addr, p->ai_addrlen) == -1)
		{
			w_close(sockfd);
			continue;
		}
	break;
	}
	if (p == nullptr) {
		// connection failed
	}
	return p;
}



/**
 * @brief W print servinfo.
 *
 * @param res Description.
 * @param fout Description.
 */
void w_print_servinfo(addrinfo *res, ostream &fout)
{
	struct addrinfo *p;
	fout << "IP addresses:" << endl;
	for(p = res;p != NULL; p = p->ai_next)
	{
		string socket_string = w_get_addrinfo_string(p);
	   fout << "  " << socket_string << endl;
	}
}

/**
 * @brief W get addrinfo string.
 *
 * @param p Description.
 *
 * @return Description.
 */
string w_get_addrinfo_string(struct addrinfo *p)
{
	stringstream sstr;
	void *addr;
	
	string ipver;
	unsigned short port = 0;
	// get the pointer to the address itself,
	// different fields in IPv4 and IPv6:
	if (p->ai_family == AF_INET) { // IPv4
		struct sockaddr_in *ipv4 = (struct sockaddr_in *)p->ai_addr;
		addr = &(ipv4->sin_addr);
		port = ntohs(ipv4->sin_port);
		ipver = "IPv4";
		char ipstr[INET_ADDRSTRLEN];
		inet_ntop(p->ai_family, addr, ipstr, sizeof ipstr);
		sstr << ipstr <<":" << port<< " (" << ipver << ")";
	}
	else { // IPv6
		struct sockaddr_in6 *ipv6 = (struct sockaddr_in6 *)p->ai_addr;
		addr = &(ipv6->sin6_addr);
		port = ntohs(ipv6->sin6_port);
		ipver = "IPv6";
		char ipstr[INET6_ADDRSTRLEN];
		inet_ntop(p->ai_family, addr, ipstr, sizeof ipstr);
		sstr << "[" << ipstr <<"]:" << port << " (" << ipver << ")";
	}
	// convert the IP to a string and print it:
	return sstr.str();
}


int w_select(int numfds, fd_set *readfds, fd_set *writefds,
		   fd_set *exceptfds, struct timeval *timeout)
{
	int n;
	if ((n=select(numfds, readfds, writefds, exceptfds, timeout)) == -1)
	{
		cerr << "select error: " << w_get_error_msg() << endl;
	}
	return n;
}

/**
 * @brief W memcpy s.
 *
 * @param dest Description.
 * @param numberOfElements Description.
 * @param src Description.
 * @param count Description.
 *
 * @return Description.
 */
int w_memcpy_s(void *dest, size_t numberOfElements, const void *src, size_t count)
{
	int err = 0;
		#ifdef OS_WIN
	err = memcpy_s(dest, numberOfElements, src, count);
		#endif
		#ifdef OS_LINUX
	memcpy(dest, src, count);
		#endif
	if (err) {
		cerr << "Error executing memcpy" << endl;
	}
	return err;
}

/**
 * @brief W get error msg.
 *
 * @return Description.
 */
string w_get_error_msg()
{
	stringstream err_msg;
	#ifdef OS_WIN
	int err_no = WSAGetLastError();
	LPVOID lpMsgBuf;
	FormatMessage(
		FORMAT_MESSAGE_ALLOCATE_BUFFER |
		FORMAT_MESSAGE_FROM_SYSTEM |
		FORMAT_MESSAGE_IGNORE_INSERTS,
		NULL,
		err_no,
		MAKELANGID(LANG_NEUTRAL, SUBLANG_DEFAULT), // Default language
		(LPTSTR) &lpMsgBuf,
		0,
		NULL);
	// Process any inserts in lpMsgBuf.
	// ..
	err_msg << "(tcp/ip error id = " << errno << ") " << (LPCTSTR)lpMsgBuf ;
	// Free the buffer.
	LocalFree( lpMsgBuf );
	#endif
	#ifdef OS_LINUX
	err_msg << "(tcp/ip error id = " << errno << ") " << strerror(errno);
	#endif
	return err_msg.str();
}

// how long a recv() on this socket waits for the next bytes before it gives up with an error.
// 0 or less turns it off (wait for ever).  it is a limit on silence, not on the whole
// message: a big message arriving slowly but steadily is never cut off
bool w_set_recv_timeout(int sockfd, int seconds)
{
	if (seconds < 0) seconds = 0;
#ifdef OS_WIN
	DWORD ms = (DWORD)seconds * 1000;
	return setsockopt(sockfd, SOL_SOCKET, SO_RCVTIMEO, (const char*)&ms, sizeof(ms)) == 0;
#else
	struct timeval tv;
	tv.tv_sec = seconds;
	tv.tv_usec = 0;
	return setsockopt(sockfd, SOL_SOCKET, SO_RCVTIMEO, (const char*)&tv, sizeof(tv)) == 0;
#endif
}

/**
 * @brief W sleep.
 *
 * @param millisec Description.
 */
void w_sleep(int millisec)
{
   #ifdef OS_WIN
	Sleep(millisec);
   #endif
   #ifdef OS_LINUX
	sleep(millisec / 1000);
   #endif
}

